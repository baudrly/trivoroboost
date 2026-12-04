#!/usr/bin/env python3
"""Fetch public Hi-C maps and run Trivoroboost on them from download to report.

    python pipelines/run.py --list
    python pipelines/run.py --group smoke
    python pipelines/run.py cohesin-loss-hct116 wapl-knockout-hap1 --runs 50
    python pipelines/run.py --group public --engine cli

For each data set: fetch (or address remotely) the maps, pick a resolution and a region both maps
hold, bin them jointly, save the per-pixel table and the dense maps, draw a figure, and add a card
to `index.html`. Needs Python 3.11+, matplotlib, and the `trivoroboost` package (engine `python`) or
the Rust binary (engine `cli`).
"""

import argparse
import hashlib
import html
import json
import shutil
import subprocess
import sys
import time
import tomllib
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
PASTEL = ["#2c4254", "#b3cde3", "#ffffff", "#fbb4ae", "#5a2b28"]
EMBER = ["#fffaf3", "#fde3c0", "#f9b97c", "#ee8148", "#d24a2c", "#96231f", "#4a0f1a"]


def log(message):
    print(message, file=sys.stderr, flush=True)


# ------------------------------------------------------------------------------------------ fetch
def md5(path):
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        while chunk := handle.read(1 << 22):
            digest.update(chunk)
    return digest.hexdigest()


def download(url, target, expected_md5=None):
    """Download `url` to `target`, resuming a partial file, and verify its checksum."""
    if target.exists() and (expected_md5 is None or md5(target) == expected_md5):
        return target
    partial = target.with_name(target.name + ".part")
    have = partial.stat().st_size if partial.exists() else 0
    request = urllib.request.Request(url, headers={"Range": f"bytes={have}-", "User-Agent": "trivoroboost-pipeline"} if have else {"User-Agent": "trivoroboost-pipeline"})
    with urllib.request.urlopen(request) as response, open(partial, "ab" if have and response.status == 206 else "wb") as out:
        total = int(response.headers.get("Content-Length", 0)) + (have if response.status == 206 else 0)
        log(f"  downloading {url} ({total / 1e6:.1f} MB)" if total else f"  downloading {url}")
        shutil.copyfileobj(response, out, 1 << 22)
    if expected_md5 and md5(partial) != expected_md5:
        partial.unlink()
        raise RuntimeError(f"{url}: checksum mismatch; the partial file was removed, run again")
    partial.rename(target)
    return target


def fetch(source, cache, mirror):
    """Local path or URL to hand to the reader for one map."""
    if source["access"] == "local":
        return str(ROOT / source["path"])
    if source["access"] == "range" and not mirror:
        return source["url"]
    name = source.get("filename") or "-".join(source["url"].split("/")[-3:])
    return str(download(source["url"], cache / name, source.get("md5")))


# ------------------------------------------------------------------------------------------- plan
def match_chromosome(name, available):
    """Find `name` among the file's chromosomes, with or without a `chr` prefix."""
    for candidate in (name, name.removeprefix("chr"), "chr" + name):
        if candidate in available:
            return candidate
    raise ValueError(f"no chromosome '{name}' in the file (it has: {', '.join(available)})")


def plan(spec, listings):
    """Choose the resolution and region for a data set, given what each file holds.

    `listings` has one (format, resolutions, chromosomes) triple per map, or None for a plain matrix.
    Returns (resolution, region); region is None for the whole genome, both are None for plain matrices.
    """
    if any(listing is None for listing in listings):
        return None, None
    shared = set.intersection(*(set(resolutions) for _, resolutions, _ in listings))
    wanted = spec.get("resolution", min(shared))
    usable = sorted(r for r in shared if r >= wanted)
    if not usable:
        raise ValueError(f"no shared resolution at or above {wanted} bp (shared: {sorted(shared)})")
    resolution = usable[0]
    if resolution != wanted:
        log(f"  {wanted} bp is not stored in every map; using {resolution} bp")
    region = spec.get("region")
    if region is None and "window" not in spec:
        return resolution, None
    lengths = dict(listings[0][2])
    if region and ":" in region:
        name, span = region.rsplit(":", 1)
        return resolution, f"{match_chromosome(name, lengths)}:{span}"
    name = match_chromosome(region, lengths) if region else max(lengths, key=lengths.get)
    window = spec.get("window", lengths[name])
    if window >= lengths[name]:
        return resolution, name
    start = lengths[name] // 3 // resolution * resolution
    return resolution, f"{name}:{start + 1}-{start + window}"


def describe(path):
    """(format, resolutions, chromosomes) of a .hic/.cool/.mcool file; None for other formats."""
    import trivoroboost

    try:
        return trivoroboost.describe(path)
    except ValueError as error:
        if "can be listed" in str(error):
            return None
        raise


# ------------------------------------------------------------------------------------------ engines
def run_python(paths, resolution, region, options, prefix):
    """Bin with the Python package; write the table and one .npy per map."""
    import trivoroboost

    contacts = trivoroboost.load(*paths, resolution=resolution, region=region)
    result = trivoroboost.bin(contacts, threshold=options["threshold"], runs=options["runs"], threads=options["threads"])
    result.write_tsv(f"{prefix}.bins.tsv")
    maps = {"density_a": result.density[0], "bin_area": result.bin_area}
    if len(contacts.counts) > 1:
        maps |= {"density_b": result.density[1], "log2_ratio": result.log2_ratio, "log2_ratio_sd": result.log2_ratio_sd, "z": result.z}
    for name, values in maps.items():
        np.save(f"{prefix}.{name}.npy", result.raster(values))
    return {"shape": list(contacts.shape), "symmetric": contacts.symmetric, "points": len(contacts), "totals": contacts.totals, "meanBins": result.mean_bins}


def run_cli(paths, resolution, region, options, prefix):
    """Bin with the Rust command-line tool, which writes the same files."""
    command = [options["binary"], *paths, "-t", str(options["threshold"]), "-r", str(options["runs"]), "-d", "-o", prefix]
    command += ["-b", str(resolution)] if resolution else []
    command += ["-g", region] if region else []
    command += ["-j", str(options["threads"])] if options["threads"] else []
    done = subprocess.run(command, capture_output=True, text=True)
    if done.returncode:
        raise RuntimeError(done.stderr.strip())
    return json.loads(done.stdout)


# ------------------------------------------------------------------------------------------- figure
def raw_matrices(prefix, shape, symmetric, paired):
    """Dense count matrices rebuilt from the per-pixel table."""
    table = np.genfromtxt(f"{prefix}.bins.tsv", names=True, dtype=None, encoding=None)
    out = []
    for column in ("count_a", "count_b")[: 2 if paired else 1]:
        m = np.zeros(shape)
        m[table["row"], table["col"]] = table[column]
        if symmetric:
            m[table["col"], table["row"]] = table[column]
        out.append(m)
    return out


def figure(spec, stats, region, resolution, prefix):
    """One row of panels: raw inputs on the left, binned results on the right."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap, LogNorm

    pastel = LinearSegmentedColormap.from_list("pastelpentine", PASTEL)
    ember = LinearSegmentedColormap.from_list("ember", EMBER)
    for cmap in (pastel, ember):
        cmap.set_bad("#d9d5cf")
    paired = "b" in spec
    load = lambda name: np.load(f"{prefix}.{name}.npy")
    small = max(stats["shape"]) <= 4096
    raw = raw_matrices(prefix, stats["shape"], stats["symmetric"], paired) if small else []
    positive = lambda m: np.where(m > 0, m, np.nan)
    log_norm = lambda m: LogNorm(max(np.nanmin(positive(m)), 1e-9), np.nanpercentile(positive(m), 99.9))
    labels = [spec["a"]["label"]] + ([spec["b"]["label"]] if paired else [])
    panels = [(f"Contacts, {label}", positive(m), ember, {"norm": log_norm(m)}, "contacts") for label, m in zip(labels, raw)]
    if paired:
        ratio = load("log2_ratio")
        limit = max(0.5, round(float(np.nanpercentile(np.abs(ratio), 99)), 1))
        if raw:
            with np.errstate(divide="ignore", invalid="ignore"):
                naive = np.log2(raw[0] / raw[1]) - np.log2(stats["totals"][0] / stats["totals"][1])
            naive[(raw[0] == 0) & (raw[1] == 0)] = np.nan
            panels.append(("Pixel-wise log2 ratio", naive, pastel, {"vmin": -limit, "vmax": limit}, "log2 A/B"))
        panels.append(("Voronoi-binned log2 ratio", ratio, pastel, {"vmin": -limit, "vmax": limit}, "log2 A/B"))
        panels.append(("z-score", load("z"), pastel, {"vmin": -5, "vmax": 5}, "z"))
    else:
        density = load("density_a")
        panels.append(("Voronoi-binned density", density, ember, {"norm": log_norm(density)}, "contacts per pixel"))
    area = load("bin_area")
    panels.append(("Bin area", area, ember, {"norm": LogNorm(max(area.min(), 0.5), max(area.max(), 2))}, "pixels"))

    extent = None
    if region and ":" in region:
        start, end = (int(v.replace(",", "")) for v in region.rsplit(":", 1)[1].split("-"))
        extent = [(start - 1) / 1e6, end / 1e6, end / 1e6, (start - 1) / 1e6]
    fig, axes = plt.subplots(1, len(panels), figsize=(3.3 * len(panels), 3.9), squeeze=False)
    for ax, (title, image, cmap, scale, unit) in zip(axes[0], panels):
        drawn = ax.imshow(image, cmap=cmap, interpolation="nearest", extent=extent, **scale)
        ax.set_title(title, fontsize=10)
        ax.tick_params(labelsize=7)
        if extent is None:
            ax.set_xticks([])
            ax.set_yticks([])
        else:
            ax.set_xlabel("Mb", fontsize=8)
        bar = fig.colorbar(drawn, ax=ax, orientation="horizontal", fraction=0.046, pad=0.14 if extent else 0.04)
        bar.set_label(unit, fontsize=8)
        bar.ax.tick_params(labelsize=7)
    where = f"{region} at {resolution:,} bp" if region else (f"whole genome at {resolution:,} bp" if resolution else "")
    fig.suptitle(f"{spec['title']}" + (f"  ({where})" if where else ""), fontsize=11)
    fig.tight_layout()
    fig.savefig(f"{prefix}.png", dpi=130)
    plt.close(fig)
    if paired:
        z = load("z")
        stats["shareAbsZAbove3"] = float(np.mean(np.abs(z) > 3))
    stats["medianBinArea"] = float(np.median(area))


# ------------------------------------------------------------------------------------------- report
def report(out, cards):
    rows = []
    for name, spec, stats in cards:
        if "error" in stats:
            body = f"<p class='error'>Failed: {html.escape(stats['error'])}</p>"
        else:
            facts = {
                "Region": stats.get("region") or "whole map",
                "Bin size": f"{stats['resolution']:,} bp" if stats.get("resolution") else "as given",
                "Contacts": " and ".join(f"{t:,.0f}" for t in stats["totals"]),
                "Non-empty pixels": f"{stats['points']:,}",
                "Bins": f"{stats['meanBins']:,.0f} on average",
                "Median bin area": f"{stats['medianBinArea']:g} pixels",
                "Time": f"{stats['seconds']:.1f} s ({stats['engine']} engine)",
            }
            if "shareAbsZAbove3" in stats:
                facts["Pixels with |z| > 3"] = f"{100 * stats['shareAbsZAbove3']:.1f}%"
            listing = "".join(f"<dt>{k}</dt><dd>{html.escape(str(v))}</dd>" for k, v in facts.items())
            body = f"<img src='{name}.png' alt='Maps for {html.escape(spec['title'])}'><dl>{listing}</dl>"
        cite = f"<p class='cite'>{html.escape(spec['citation'])}</p>" if "citation" in spec else ""
        rows.append(f"<section><h2>{html.escape(spec['title'])}</h2><p>{html.escape(spec['biology'])}</p>{cite}{body}</section>")
    style = "body{font:15px/1.5 system-ui,sans-serif;color:#1c3144;background:#e9eeec;margin:0;padding:24px}h1,h2{font-family:Charter,Georgia,serif}section{background:#fff;border:1px solid #d3dbd9;border-radius:8px;padding:16px 20px;margin:0 0 18px;max-width:1500px}img{max-width:100%}dl{display:grid;grid-template-columns:12em 1fr;gap:2px 12px;margin:8px 0 0}dt{color:#5d6f7c}dd{margin:0}.cite{color:#5d6f7c;margin-top:-8px}.error{color:#c9502f;font-weight:600}"
    (out / "index.html").write_text(f"<!DOCTYPE html><html lang='en'><meta charset='utf-8'><title>Trivoroboost pipeline report</title><style>{style}</style><h1>Trivoroboost pipeline report</h1>{''.join(rows)}</html>")
    (out / "summary.json").write_text(json.dumps({name: stats for name, _, stats in cards}, indent=1))


# --------------------------------------------------------------------------------------------- main
def process(name, spec, args, engine, options):
    sources = [spec["a"]] + ([spec["b"]] if "b" in spec else [])
    with ThreadPoolExecutor(len(sources)) as pool:
        paths = list(pool.map(lambda s: fetch(s, args.cache, args.mirror), sources))
        listings = list(pool.map(describe, paths))
    resolution, region = plan(spec, listings)
    log(f"  {' vs '.join(s['label'] for s in sources)}: {region or 'whole map'}" + (f", {resolution:,} bp bins" if resolution else ""))
    prefix = str(args.out / name)
    started = time.time()
    stats = engine(paths, resolution, region, options | {"threshold": spec.get("threshold", args.threshold)}, prefix)
    stats |= {"seconds": time.time() - started, "engine": args.engine, "resolution": resolution, "region": region}
    figure(spec, stats, region, resolution, prefix)
    log(f"  {stats['points']:,} pixels into {stats['meanBins']:,.0f} bins in {stats['seconds']:.1f} s")
    return stats


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("names", nargs="*", help="data sets to run (see --list)")
    parser.add_argument("--group", choices=["smoke", "public", "all"], help="run a whole group instead of naming data sets")
    parser.add_argument("--list", action="store_true", help="list the data sets and exit")
    parser.add_argument("--registry", type=Path, default=Path(__file__).with_name("datasets.toml"), help="TOML file describing the data sets")
    parser.add_argument("--out", type=Path, default=Path("trivoroboost-results"), help="output folder [%(default)s]")
    parser.add_argument("--cache", type=Path, default=Path.home() / ".cache" / "trivoroboost", help="where downloads are kept [%(default)s]")
    parser.add_argument("--engine", choices=["python", "cli"], default="python", help="python: the trivoroboost package; cli: the Rust binary")
    parser.add_argument("--binary", default=str(ROOT / "rust/target/release/trivoroboost"), help="Rust binary for --engine cli [%(default)s]")
    parser.add_argument("--threshold", type=float, default=20, help="minimum contacts per bin and map, unless the data set sets its own [%(default)s]")
    parser.add_argument("--runs", type=int, default=20, help="realisations to average [%(default)s]")
    parser.add_argument("--threads", type=int, help="worker threads [all cores]")
    parser.add_argument("--mirror", action="store_true", help="download remote .hic files whole instead of reading them by range requests")
    args = parser.parse_args()

    registry = tomllib.loads(args.registry.read_text())
    if args.list:
        for name, spec in registry.items():
            print(f"{name:30s} {spec['group']:7s} {spec['title']}")
        return 0
    chosen = args.names or [n for n, s in registry.items() if args.group in ("all", s["group"])]
    unknown = [n for n in chosen if n not in registry]
    if unknown or not chosen:
        parser.error(f"unknown data set(s): {', '.join(unknown)}" if unknown else "name data sets or use --group (see --list)")
    args.out.mkdir(parents=True, exist_ok=True)
    args.cache.mkdir(parents=True, exist_ok=True)
    engine = {"python": run_python, "cli": run_cli}[args.engine]
    options = {"runs": args.runs, "threads": args.threads, "binary": args.binary}
    cards = []
    for name in chosen:
        log(f"{name}: {registry[name]['title']}")
        try:
            stats = process(name, registry[name], args, engine, options)
        except Exception as error:  # one unreachable data set must not stop the others
            log(f"  failed: {error}")
            stats = {"error": str(error)}
        cards.append((name, registry[name], stats))
    report(args.out, cards)
    log(f"report: {args.out / 'index.html'}")
    return int(any("error" in stats for _, _, stats in cards))


if __name__ == "__main__":
    sys.exit(main())
