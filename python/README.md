# trivoroboost (Python)

Python bindings to the Rust implementation of [Trivoroboost](https://github.com/baudrly/trivoroboost): adaptive binning of Hi-C contact maps on the Delaunay graph of their non-empty pixels.

```sh
pip install ./python        # from the repository root; needs a Rust toolchain. Also installs the `trivoroboost` command
```

```python
import trivoroboost as tvb

tvb.describe("sample.mcool")                                  # ('mcool', [1000, 5000, ...], [('chr1', 248956422), ...])

contacts = tvb.load("control.mcool", "treated.hic", resolution=10_000, region="chr2L:5,000,001-10,000,000")
result = tvb.bin(contacts, threshold=20, runs=20)

ratio = result.raster(result.log2_ratio)                      # 2-D float32 array, defined on every pixel
z = result.raster(result.z)
table = tvb.to_frame(result)                                  # pandas: one row per non-empty pixel, with coordinates
```

Arrays work too:

```python
contacts = tvb.from_dense(a, b)             # NumPy matrices of raw counts
contacts = tvb.from_sparse(a, b)            # SciPy sparse matrices
contacts = tvb.from_coo(row, col, [counts_a, counts_b], shape)
```

`load` reads `.cool`, `.mcool`, `.hic` (local or over HTTP), `.pairs`, `.bg2`, HiC-Pro (`bins="sample_abs.bed"`), sparse or dense text and `.npy`; see the [Rust README](../rust/README.md) for the details of each. A single map gives an adaptive density estimate; a pair gives the log₂ ratio, its spread across realisations and a z-score.

`bin` releases the GIL and runs realisations on `threads` cores (all by default). Results are identical for a given `seed`, whatever the thread count.

`python -m trivoroboost ...` (or the `trivoroboost` command) is the same command-line tool as the Rust binary.

## Tests

```sh
pip install pytest scipy pandas cooler hictkpy pyarrow
pytest python/tests
```

The tests write one small genome in every supported format with cooler and hictk, and check that each reader returns exactly the counts that went in, for whole chromosomes, sub-regions, rectangles within and between chromosomes, and the whole genome.
