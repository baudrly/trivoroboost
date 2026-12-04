# trivoroboost (Rust)

The Rust implementation of [Trivoroboost](https://github.com/baudrly/trivoroboost): adaptive binning of Hi-C contact maps on the Delaunay graph of their non-empty pixels. It is a library, a command-line tool, and the engine behind the Python package.

```sh
cargo install --path rust            # or: cargo build --release --manifest-path rust/Cargo.toml

trivoroboost --list sample.mcool
trivoroboost control.mcool treated.hic -b 10000 -g chr2L:5,000,001-10,000,000 -d -o out
trivoroboost https://example.org/map.hic -b 25000 -g chr8        # remote .hic, read by range requests
trivoroboost counts.matrix --bins counts_abs.bed -g chr1          # HiC-Pro
```

## Formats

| Format | Notes |
|---|---|
| Cooler `.cool`, `.mcool` | Pure Rust, no HDF5 library needed. Give `-b` for `.mcool`, or a `file.mcool::/resolutions/N` path. |
| Juicer `.hic`, versions 6 to 9 | Local or `http(s)://`. Remote files are read by range requests: only the blocks covering the region are transferred. Versions 8 and 9 are tested against hictk; 6 and 7 follow the format description but are untested. |
| 4DN `.pairs` | Binned on the fly at `-b`. |
| bedGraph2 `.bg2` | Bin size taken from the file. |
| HiC-Pro `.matrix` | With `--bins sample_abs.bed`. |
| Sparse `row col value [value2]`, dense text, NumPy `.npy` | No coordinates, so no `-g`. |

Text formats may be gzipped. Formats are detected from content; if chromosome names are plain numbers, name the text format with `--format pairs` or `--format bg2`. Chromosome names match with or without a `chr` prefix, so two files that disagree on it can still be compared.

Without `-g` the whole genome is binned. `--region2` gives a rectangular extract, for example between two chromosomes. A region takes every bin it touches.

## Output

`<prefix>.bins.tsv` has one line per non-empty pixel: genomic coordinates when known, matrix indices, counts, the bin in the first partition, and the ensemble means (`density_a`, `density_b`, `log2_ratio`, `log2_ratio_sd`, `z`, `bin_area`). With `-d`, each map is also written as a float32 `.npy` matrix (at reduced resolution if a side exceeds 4096 bins).

Results are reproducible for a given `--seed` and do not depend on the number of threads.

## Library

```rust
use trivoroboost::{Options, Symmetry, build_contacts, io, voronoi_bin};

let query = io::Query { resolution: Some(10_000), region: Some("chr2L:1-5000000".parse()?), ..Default::default() };
let maps = vec![io::read("a.mcool", &query)?, io::read("b.hic", &query)?];
let contacts = build_contacts(maps, Symmetry::Auto)?;
let (geometry, result) = voronoi_bin(&contacts, &Options::default(), 20, 0);
let image = result.raster(&geometry, &result.log_ratio);
```

`cargo test --manifest-path rust/Cargo.toml` runs the unit tests. The format readers are tested from Python, against cooler and hictk.
