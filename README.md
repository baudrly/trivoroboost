<p align="center"><img src="assets/logo.png" width="140" alt=""></p>

# Trivoroboost

Scalable local 2D binning of contact maps using Voronoi diagrams and Delaunay triangulations.

Hi-C contact maps are dense near the diagonal and almost empty far from it, so no single bin size suits a whole map, and the pixel-wise ratio of two maps is mostly noise. Trivoroboost grows bins only where the data are thin. Every non-empty pixel starts as its own bin (its Voronoi cell); bins that hold too few contacts are fused with a neighbour along the Delaunay triangulation until each one passes a threshold. Averaging many random runs gives a smooth map whose resolution follows the data.

It handles a single map (adaptive density estimate) or a pair (log₂ ratio, with a z-score for every bin). It is the Voronoi successor of [Serpentine](https://github.com/koszullab/serpentine).

**Try it:** <https://baudrly.github.io/trivoroboost/>. Everything runs in your browser; no data are uploaded.

## What you get

| | |
|---|---|
| Web app | Drop one or two matrices, tune the threshold, and compare linked maps. A WebGL view drapes any map over the contact-density landscape. |
| Command line | `trivoroboost A.csv B.csv -o out` writes a table of bins and, with `-d`, dense matrices. |
| Library | Dependency-free ES modules (`src/core`) that run in browsers, workers and Node 20+. |

## Quick start

```sh
git clone https://github.com/baudrly/trivoroboost && cd trivoroboost

npm run serve                      # web app at http://localhost:8000
npm test                           # unit tests (no install step needed)

node bin/trivoroboost.js demos/A.csv demos/B.csv -t 20 -r 20 -d -o demo
```

```js
import { contactsFromDense, voronoiBin } from './src/core/index.js';

const contacts = contactsFromDense([a, b], [n, n]);      // row-major arrays of counts
const result = voronoiBin(contacts, { threshold: 20, runs: 20 });
const map = result.raster(result.logRatio);              // Float32Array, n × n
```

## Input

Dense matrices or sparse `row col value` tables, separated by commas, tabs, semicolons or spaces, gzipped or not. The format is detected. Also accepted: a four-column `row col valueA valueB` table for a pair, and sparse tables that start with a `rows cols nnz` line (hicstuff/GRAAL). Header and comment lines are skipped.

Symmetric maps are detected and folded onto their upper triangle, whether you supply the full matrix or one triangle. Rectangular (inter-chromosomal) maps work too.

Thresholds are expressed in contacts, so give raw counts rather than balanced or normalised values.

## Options

| Option | CLI | Default | Meaning |
|---|---|---|---|
| Threshold | `-t` | 20 | Every bin must hold at least this many contacts in each map. |
| Criterion | `-c` | `count` | `se` reads the threshold as the largest tolerated standard error of the log₂ value instead. |
| Policy | `-p` | `random` | Which neighbour a weak bin fuses with: `random`, `distance` (random, nearer favoured), `nearest` or `weakest`. |
| Realisations | `-r` | 20 | Random runs to average. |
| Seed | `-s` | 0 | Results are reproducible for a given seed, whatever the number of threads. |
| Threads | `-j` | all cores | Realisations are spread over workers. |

## Output

`<prefix>.bins.tsv` has one line per non-empty pixel: its counts, its bin in the first realisation, and the ensemble means (`density_a`, `density_b`, `log2_ratio`, `log2_ratio_sd`, `z`, `bin_area`). With `-d`, each of these is also written as a dense matrix in which empty pixels take the value of the Voronoi cell they fall in.

`log2_ratio` is log₂(A/B) after scaling both maps to the same total. `z` is the Wald statistic of that ratio; for the bins of a single realisation it is close to standard normal when the two maps do not differ, while its mean over realisations is conservative.

## How it works

1. **Points.** Non-empty pixels become points; a pair of maps shares one point set.
2. **Graph.** Their Delaunay triangulation gives each point its neighbours, including across empty stretches.
3. **Agglomeration.** Bins below the threshold are visited in random order and fused with an adjacent bin, repeatedly, until none is left. Bins live in a union-find forest and remember only their boundary points, so a run takes near-linear time.
4. **Ensemble.** The run is repeated with different seeds, in parallel, and averaged per pixel.
5. **Raster.** A discrete Voronoi diagram, computed once by an exact distance transform, paints the result onto the matrix.

## Performance

Measured on two cores of a 2.1 GHz Xeon, Node 22, single thread unless noted (`npm run bench`):

| Non-empty pixels | Delaunay graph | One realisation |
|---:|---:|---:|
| 28 thousand (256²) | 0.03 s | 0.014 s |
| 409 thousand (1024²) | 0.30 s | 0.29 s |
| 3.4 million (3072²) | 3.2 s | 5.8 s |

The 216 × 216 demonstration pair takes 0.8 s end to end for 20 realisations from the command line.

On synthetic pairs with a known differential signal (`bench/synth.js`), the binned log₂ ratio has a root-mean-square error of 0.19 to 0.25 across a 250-fold range of sequencing depth, the same as Serpentine (0.20 to 0.25), against 0.38 to 0.86 for the pixel-wise ratio. A fixed bin size chosen with hindsight can do better at high depth; adaptive binning removes the need to choose one.

## What changed in 1.0

Version 0.1.0 was a prototype. This release is a rewrite.

- **Pairs are binned jointly.** 0.1.0 binned A and B separately and then matched bins by coordinates that no longer coincided, so its binned ratio was not meaningful.
- **Single maps work.** 0.1.0 tested both channels against the threshold even when there was only one, and merged everything.
- **No point cap.** 0.1.0 kept the 10 000 brightest pixels and dropped the sparse ones that binning exists for.
- **Fast.** A realisation of 20 000 points went from 6.3 s to 0.02 s; cost grows near-linearly instead of quadratically.
- **Exact bins.** A bin is the union of its members' Voronoi cells, not a new cell around a moved centroid.
- **Honest ratios.** Libraries are scaled to equal depth; no pseudocount, and undefined pixels are drawn as undefined.
- **Ensemble averaging, z-scores, a standard-error criterion, seeds, gzip without extra libraries, rectangular maps, a 3D view, a CLI and tests** are new.
- The notebook that started the project is kept, unchanged, in `prototype/`.

## Layout

```
index.html, style.css   web app shell
src/core/               the library: parsing, graph, agglomeration, raster, statistics, worker pool
src/app/                web app: 2D map grid, WebGL terrain, colormaps, file handling
bin/trivoroboost.js     command-line tool
bench/                  synthetic data with known truth, timing
test/                   unit tests (node --test)
vendor/delaunator.js    Delaunay triangulation (ISC licence, Mapbox)
demos/                  a 216 × 216 pair
```

## Credits

Gael Millot, Alex Galitsyna, Jiachan Bai and Vittore Scolari, as well as the Génopole D4Gen event at Évry, France, for the initial prototype.
