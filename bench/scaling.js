#!/usr/bin/env node
// Time each stage of the pipeline on synthetic pairs of growing size. One JSON line per size.
import { synthesize, delaunayGraph, labelGrid, cellAreas, gridFor, agglomerate, createAccumulator, accumulate } from '../src/core/index.js';

const sizes = process.argv.slice(2).map(Number);
const time = (fn) => {
  const t = performance.now();
  const out = fn();
  return [out, performance.now() - t];
};
agglomerate(delaunayGraph([0, 0, 1, 1], [0, 1, 0, 1]), [0, 0, 1, 1], [0, 1, 0, 1], [Float64Array.of(1, 1, 1, 1)]); // warm-up
synthesize({ n: 96 });
for (const n of sizes.length ? sizes : [128, 256, 512, 1024, 2048, 3072]) {
  const { contacts } = synthesize({ n, depth: 4 * n * n, seed: 1 });
  const { row, col, counts, shape, totals } = contacts;
  const [graph, delaunay] = time(() => delaunayGraph(row, col));
  const grid = gridFor(shape, 1);
  const [labels, voronoi] = time(() => labelGrid(row, col, shape, grid, true));
  const areas = cellAreas(labels, row.length, shape, grid, true);
  const runs = [0, 1, 2].map((seed) => time(() => agglomerate(graph, row, col, counts, { threshold: 20, seed })));
  const [, stats] = time(() => accumulate(createAccumulator(row.length, 2), runs[0][0], areas, totals));
  console.log(JSON.stringify({ n, points: row.length, edges: graph.targets.length / 2, bins: runs[0][0].nBins, passes: runs[0][0].passes, ms: { delaunay, voronoi, agglomerate: Math.min(...runs.map((r) => r[1])), stats }, heapMB: Math.round(process.memoryUsage().rss / 2 ** 20) }));
}
