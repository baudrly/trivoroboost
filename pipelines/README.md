# Pipelines

`run.py` goes from public data to a report in one command: fetch the maps (or address them remotely), choose a resolution and region that both maps hold, bin them jointly, save tables and matrices, draw a figure per data set, and write `index.html`.

```sh
python pipelines/run.py --list
python pipelines/run.py --group smoke                       # three small inputs, under a minute
python pipelines/run.py cohesin-loss-hct116 --runs 50
python pipelines/run.py --group public --engine cli         # use the Rust binary instead of the Python package
```

It needs Python 3.11+, matplotlib and either the `trivoroboost` Python package (default) or the Rust binary (`--engine cli`, see `--binary`). Both engines write the same files.

## Data sets

| Name | Comparison | Source |
|---|---|---|
| `cohesin-loss-hct116` | RAD21 degraded for 6 h against untreated, human HCT-116 | Rao et al. 2017, `.hic` |
| `cohesin-recovery-hct116` | 3 h after auxin withdrawal against still depleted | Rao et al. 2017, `.hic` |
| `cell-identity-gm12878-k562` | Two human cell types around the β-globin locus | Rao, Huntley et al. 2014, `.hic` |
| `wapl-knockout-hap1` | WAPL knockout against wild type, HAP1 | Haarhuis et al. 2017, `.hic` |
| `scc4-knockout-hap1` | SCC4 knockout against wild type, HAP1 | Haarhuis et al. 2017, `.hic` |
| `dxz4-deletion-inactive-x` | DXZ4 deleted on the inactive X against control, RPE1 | Darrow, Huntley et al. 2016, `.hic` |
| `tnf-alpha-imr90` | IMR90 fibroblasts with and without TNF-α | Jin et al. 2013, `.hic` |
| `enzyme-control-kc167` | Drosophila Kc167 cut with DpnII or HinfI (a technical control) | Cubeñas-Potts, Rowley et al. 2017, `.hic` |
| `differentiation-hff-hesc` | Human fibroblasts against embryonic stem cells, Micro-C | Krietenstein et al. 2020, `.mcool` |
| `cohesin-loss-mesc` | RAD21 degraded against untreated, mouse ES cells, Micro-C | Hsieh et al. 2022, `.mcool` |
| `ctcf-loss-mesc`, `wapl-loss-mesc` | CTCF or WAPL degraded, mouse ES cells, Micro-C | Hsieh et al. 2022, `.mcool` |
| `demo-pair`, `chr22-remote-hic`, `gm12878-genome-cool` | Smoke tests: plain text, remote `.hic`, downloaded `.cool` | this repository, hic-straw, cooler |

The `.hic` maps live on the Aiden lab's public bucket and are tens of gigabytes each. They are **not downloaded**: the reader requests only the blocks that cover the region. Pass `--mirror` to download them whole instead. The `.mcool` files (cooltools test data, a few chromosomes each) are downloaded once to `~/.cache/trivoroboost` and checked against their MD5.

The two mouse degron comparisons for CTCF and WAPL use the untreated RAD21-degron line as control, because it is the only untreated map in that index; they therefore include line-to-line differences.

A failure on one data set (a host that is down, a missing chromosome) is reported in the summary and does not stop the others; the exit status is then 1.

## Your own data

Copy an entry of `datasets.toml` into a file of your own and point to it:

```toml
[my-experiment]
group = "mine"
title = "Knock-down against control"
biology = "What was done."
a = { label = "control", path = "/data/control.mcool", access = "local" }
b = { label = "knock-down", url = "https://example.org/kd.hic", access = "range" }
resolution = 5000
region = "chr3:10,000,001-14,000,000"
```

```sh
python pipelines/run.py --registry mine.toml my-experiment
```

`a` and `b` may be in different formats and may disagree on the `chr` prefix. Leave out `b` for a single map.

## Output

For each data set `NAME`, in `--out` (default `trivoroboost-results/`): `NAME.bins.tsv`, one `NAME.<map>.npy` per result map, `NAME.png`, and for the run as a whole `index.html` and `summary.json`.
