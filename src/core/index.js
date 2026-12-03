import { prepare } from './geometry.js';
import { paint } from './raster.js';
import { runEnsemble, finalize } from './ensemble.js';

export { rng, shuffle, poisson } from './rng.js';
export { delaunayGraph } from './graph.js';
export { agglomerate } from './agglomerate.js';
export { labelGrid, cellAreas, gridFor, paint } from './raster.js';
export { createAccumulator, accumulate, mergeAccumulators, finalize, runEnsemble } from './ensemble.js';
export { tokenize, detectFormat, buildContacts, contactsFromDense } from './contacts.js';
export { synthesize } from './synth.js';
export { Pool } from './pool.js';
export { prepare } from './geometry.js';
export { resultColumns, toTsv, toCsv } from './output.js';

/**
 * Voronoi-bin one contact map, or a pair of maps jointly, and average `runs` random realisations.
 * @param {object} contacts  Output of `buildContacts`, `contactsFromDense` or `synthesize`.
 * @param {object} [opts]    `threshold`, `criterion`, `policy`, `runs`, `seed` (see `agglomerate`).
 * @returns {object} Per-point ensemble means (see `finalize`), the first partition as `bins`, the
 *   geometry as `geometry`, and `raster(values)` painting any per-point array onto the matrix grid.
 */
export function voronoiBin(contacts, opts = {}) {
  const geometry = prepare(contacts);
  const { acc, bins } = runEnsemble(geometry.graph, contacts, geometry.areas, opts);
  return { ...finalize(acc), bins, geometry, raster: (values) => paint(geometry.labels, values) };
}
