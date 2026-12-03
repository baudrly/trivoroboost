import { rng, poisson } from './rng.js';

/**
 * Synthetic pair of Hi-C-like maps with a known differential signal.
 * Both conditions share a power-law distance decay, domains and corner loops; condition B is
 * condition A multiplied by 2^truth, where `truth` holds one strengthened and one weakened domain,
 * a gained loop, a stripe and a broad off-diagonal patch. Counts are Poisson draws.
 * `truth` is expressed after depth normalisation, i.e. it is what a perfect estimator of
 * log2(A/B) between equally sequenced libraries would return (note the sign: positive = higher in A).
 * @param {{n?: number, depth?: number, seed?: number, differential?: boolean}} [opts]
 *   `depth` is the expected number of contacts per condition; `differential: false` gives a null pair.
 * @returns {{contacts: object, truth: Float32Array}}
 */
export function synthesize({ n = 200, depth = 2e5, seed = 1, differential = true } = {}) {
  const rand = rng(seed);
  const bounds = [0];
  while (bounds.at(-1) < n) bounds.push(Math.min(n, bounds.at(-1) + Math.round(n * (0.06 + 0.12 * rand()))));
  const domain = new Int32Array(n);
  for (let d = 0; d + 1 < bounds.length; d++) domain.fill(d, bounds[d], bounds[d + 1]);
  const nd = bounds.length - 1;
  const pick = (k) => Math.min(nd - 1, Math.floor((nd * (k + 0.5)) / 4));
  const [gain, loss, loop, stripe] = [0, 1, 2, 3].map(pick);
  const sigma = Math.max(1, n / 70);
  const blob = (i, j, ci, cj) => Math.exp(-((i - ci) ** 2 + (j - cj) ** 2) / (2 * sigma * sigma));

  const size = (n * (n + 1)) / 2;
  const lamA = new Float64Array(size);
  const lamB = new Float64Array(size);
  let sumA = 0;
  let sumB = 0;
  for (let i = 0, p = 0; i < n; i++) {
    for (let j = i; j < n; j++, p++) {
      let base = (j - i + 1) ** -1.08;
      const d = domain[i];
      if (d === domain[j]) base *= 2.2;
      for (let t = 0; t < nd; t++) base *= 1 + 2 * blob(i, j, bounds[t] + 1, bounds[t + 1] - 2);
      let delta = 0;
      if (differential) {
        if (d === domain[j]) delta += d === gain ? 1 : d === loss ? -1 : 0;
        delta += 1.5 * blob(i, j, bounds[loop] + 1, bounds[loop + 1] - 2);
        if (Math.abs(i - bounds[stripe]) < Math.max(1, n / 100) && j > i && j < bounds[stripe] + n / 4) delta += 1;
        if (i > 0.12 * n && i < 0.3 * n && j > 0.68 * n && j < 0.9 * n) delta -= 0.6;
      }
      sumA += lamA[p] = base * 2 ** delta;
      sumB += lamB[p] = base;
    }
  }
  const shift = Math.log2(sumA / sumB);
  const truth = new Float32Array(n * n);
  const row = [];
  const col = [];
  const a = [];
  const b = [];
  for (let i = 0, p = 0; i < n; i++) {
    for (let j = i; j < n; j++, p++) {
      truth[i * n + j] = truth[j * n + i] = Math.log2(lamA[p] / lamB[p]) - shift;
      const ca = poisson((lamA[p] * depth) / sumA, rand);
      const cb = poisson((lamB[p] * depth) / sumB, rand);
      if (ca + cb === 0) continue;
      row.push(i);
      col.push(j);
      a.push(ca);
      b.push(cb);
    }
  }
  const counts = [Float64Array.from(a), Float64Array.from(b)];
  return { contacts: { shape: [n, n], symmetric: true, row: Uint32Array.from(row), col: Uint32Array.from(col), counts, totals: counts.map((c) => c.reduce((s, v) => s + v, 0)) }, truth };
}
