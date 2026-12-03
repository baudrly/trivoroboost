import { agglomerate } from './agglomerate.js';

const FIELDS = ['logRatio', 'logRatioSq', 'z', 'binArea', 'binPoints'];

/** Per-point running sums over binning realisations. */
export function createAccumulator(n, K) {
  const acc = { n, K, runs: 0, nBins: 0, density: Array.from({ length: K }, () => new Float64Array(n)) };
  for (const f of FIELDS) acc[f] = new Float64Array(n);
  return acc;
}

/** Fold one realisation (the output of `agglomerate`) into the accumulator. */
export function accumulate(acc, bins, areas, totals) {
  const { label, nBins, sums, size } = bins;
  const { n, K } = acc;
  const binArea = new Float64Array(nBins);
  for (let i = 0; i < n; i++) binArea[label[i]] += areas[i];
  const lr = new Float64Array(nBins);
  const z = new Float64Array(nBins);
  if (K > 1) {
    const [a, b] = sums;
    const offset = Math.log(totals[0] / totals[1]);
    for (let j = 0; j < nBins; j++) {
      const d = Math.log(a[j] / b[j]) - offset;
      lr[j] = d / Math.LN2;
      z[j] = d / Math.sqrt(1 / a[j] + 1 / b[j]);
    }
  }
  for (let i = 0; i < n; i++) {
    const j = label[i];
    for (let k = 0; k < K; k++) acc.density[k][i] += sums[k][j] / binArea[j];
    acc.logRatio[i] += lr[j];
    acc.logRatioSq[i] += lr[j] * lr[j];
    acc.z[i] += z[j];
    acc.binArea[i] += binArea[j];
    acc.binPoints[i] += size[j];
  }
  acc.runs++;
  acc.nBins += nBins;
  return acc;
}

/** Add accumulator `b` into `a` (used to combine the partial sums of parallel workers). */
export function mergeAccumulators(a, b) {
  for (const f of FIELDS) for (let i = 0; i < a.n; i++) a[f][i] += b[f][i];
  for (let k = 0; k < a.K; k++) for (let i = 0; i < a.n; i++) a.density[k][i] += b.density[k][i];
  a.runs += b.runs;
  a.nBins += b.nBins;
  return a;
}

/**
 * Ensemble means per point: contact density per channel (contacts per pixel), depth-normalised
 * log2 ratio with its between-realisation standard deviation, Wald z-score, and bin size.
 */
export function finalize(acc) {
  const { n, runs } = acc;
  const mean = (sum) => Float64Array.from(sum, (v) => v / runs);
  const logRatio = mean(acc.logRatio);
  const sd = new Float64Array(n);
  for (let i = 0; i < n; i++) sd[i] = Math.sqrt(Math.max(0, acc.logRatioSq[i] / runs - logRatio[i] * logRatio[i]));
  return { runs, meanBins: acc.nBins / runs, density: acc.density.map(mean), logRatio, sd, z: mean(acc.z), binArea: mean(acc.binArea), binPoints: mean(acc.binPoints) };
}

/** Run realisations seeded `seed`, `seed + 1`, ... and return their accumulator plus the first partition. */
export function runEnsemble(graph, contacts, areas, { runs = 1, seed = 0, onRun, ...opts } = {}) {
  const acc = createAccumulator(contacts.row.length, contacts.counts.length);
  let bins;
  for (let r = 0; r < runs; r++) {
    const b = agglomerate(graph, contacts.row, contacts.col, contacts.counts, { ...opts, seed: seed + r });
    accumulate(acc, b, areas, contacts.totals);
    bins ??= b;
    onRun?.(r + 1);
  }
  return { acc, bins };
}
