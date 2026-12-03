import { rng, shuffle } from './rng.js';

const LN2_SQ = Math.LN2 * Math.LN2;

/** Neighbour-selection policies: each returns the index (into `cand`) of the bin to fuse with. */
const POLICIES = {
  /** Sample a neighbour uniformly, as Serpentine does on the pixel lattice. */
  random(k, cand, m, s, rand) {
    return (rand() * m) | 0;
  },
  /** Sample a neighbour with probability proportional to inverse squared centroid distance. */
  distance(k, cand, m, s, rand) {
    const w = s.weight;
    let total = 0;
    for (let i = 0; i < m; i++) total += w[i] = 1 / (dist2(s, k, cand[i]) + Number.EPSILON);
    let u = rand() * total;
    let i = 0;
    while (i < m - 1 && (u -= w[i]) >= 0) i++;
    return i;
  },
  /** Deterministically pick the neighbour with the closest centroid. */
  nearest(k, cand, m, s) {
    return argmin(m, (i) => dist2(s, k, cand[i]));
  },
  /** Pick the neighbour holding the fewest contacts, which evens out bin totals. */
  weakest(k, cand, m, s) {
    return argmin(m, (i) => s.total[cand[i]]);
  },
};

function dist2(s, a, b) {
  const dx = s.cx[a] - s.cx[b];
  const dy = s.cy[a] - s.cy[b];
  return dx * dx + dy * dy;
}

function argmin(m, key) {
  let best = 0;
  let bestKey = key(0);
  for (let i = 1; i < m; i++) {
    const v = key(i);
    if (v < bestKey) {
      bestKey = v;
      best = i;
    }
  }
  return best;
}

/**
 * Randomised agglomeration of Voronoi cells along the Delaunay graph.
 *
 * Every point starts as its own bin. Bins that fail the sufficiency criterion are visited in
 * random order and fused with one adjacent bin until every bin passes (or one bin is left).
 * Bins are tracked with a union-find forest; each bin keeps a linked list of the member points
 * that still touch another bin, so enumerating its neighbours costs O(perimeter), not O(area).
 *
 * @param {{offsets: Uint32Array, targets: Uint32Array}} graph  Delaunay graph (CSR).
 * @param {ArrayLike<number>} row
 * @param {ArrayLike<number>} col
 * @param {Float64Array[]} counts  One array of per-point counts per channel.
 * @param {object} [opts]
 * @param {number} [opts.threshold=20]  Minimum count per channel (`criterion: 'count'`), or the
 *   largest tolerated standard error of the log2 value (`criterion: 'se'`).
 * @param {'count'|'se'} [opts.criterion='count']
 * @param {'random'|'distance'|'nearest'|'weakest'} [opts.policy='random']
 * @param {number} [opts.seed=0]
 * @returns {{label: Uint32Array, nBins: number, sums: Float64Array[], size: Uint32Array, cx: Float64Array, cy: Float64Array, passes: number}}
 */
export function agglomerate(graph, row, col, counts, { threshold = 20, criterion = 'count', policy = 'random', seed = 0 } = {}) {
  const { offsets, targets } = graph;
  const n = row.length;
  const K = counts.length;
  const rand = rng(seed);
  const choose = POLICIES[policy];
  const sums = counts.map((c) => Float64Array.from(c));
  const s = { cx: Float64Array.from(col), cy: Float64Array.from(row), total: new Float64Array(n), weight: new Float64Array(16) };
  const { cx, cy, total } = s;
  for (const c of sums) for (let i = 0; i < n; i++) total[i] += c[i];

  const parent = new Uint32Array(n);
  const size = new Uint32Array(n).fill(1);
  const head = new Int32Array(n);
  const tail = new Int32Array(n);
  const next = new Int32Array(n).fill(-1);
  for (let i = 0; i < n; i++) parent[i] = head[i] = tail[i] = i;

  const find = (i) => {
    let r = i;
    while (parent[r] !== r) r = parent[r];
    while (parent[i] !== r) {
      const p = parent[i];
      parent[i] = r;
      i = p;
    }
    return r;
  };

  const seLimit = threshold * threshold * LN2_SQ;
  const deficient =
    criterion === 'se'
      ? (b) => {
          let v = 0;
          for (let k = 0; k < K; k++) v += 1 / sums[k][b];
          return v > seLimit;
        }
      : (b) => {
          for (let k = 0; k < K; k++) if (sums[k][b] < threshold) return true;
          return false;
        };

  const seen = new Uint32Array(n);
  let stamp = 0;
  let cand = new Uint32Array(16);

  /** Collect the distinct bins adjacent to bin `k` into `cand`, pruning interior members. */
  const neighbours = (k) => {
    stamp++;
    let m = 0;
    for (let prev = -1, p = head[k]; p !== -1; ) {
      const after = next[p];
      let boundary = false;
      for (let e = offsets[p]; e < offsets[p + 1]; e++) {
        const r = find(targets[e]);
        if (r === k) continue;
        boundary = true;
        if (seen[r] === stamp) continue;
        seen[r] = stamp;
        if (m === cand.length) {
          const grown = new Uint32Array(2 * m);
          grown.set(cand);
          cand = grown;
          s.weight = new Float64Array(2 * m);
        }
        cand[m++] = r;
      }
      if (boundary) prev = p;
      else if (prev === -1) head[k] = after;
      else next[prev] = after;
      if (!boundary && after === -1) tail[k] = prev;
      p = after;
    }
    return m;
  };

  /** Fuse bins `a` and `b` (both roots); returns the surviving root. */
  const union = (a, b) => {
    if (size[a] < size[b]) [a, b] = [b, a];
    const wa = total[a];
    const wb = total[b];
    const w = wa + wb;
    if (w > 0) {
      cx[a] = (cx[a] * wa + cx[b] * wb) / w;
      cy[a] = (cy[a] * wa + cy[b] * wb) / w;
    }
    total[a] = w;
    for (let k = 0; k < K; k++) sums[k][a] += sums[k][b];
    size[a] += size[b];
    parent[b] = a;
    if (head[a] === -1) head[a] = head[b];
    else next[tail[a]] = head[b];
    if (head[b] !== -1) tail[a] = tail[b];
    return a;
  };

  let work = new Uint32Array(n);
  let queue = new Uint32Array(n);
  const queued = new Uint32Array(n);
  let len = 0;
  for (let i = 0; i < n; i++) if (deficient(i)) work[len++] = i;
  let passes = 0;
  let nBins = n;
  while (len > 0) {
    passes++;
    shuffle(work, len, rand);
    let queueLen = 0;
    for (let i = 0; i < len; i++) {
      const k = work[i];
      if (parent[k] !== k || !deficient(k)) continue;
      const m = neighbours(k);
      if (m === 0) continue;
      const r = union(k, cand[choose(k, cand, m, s, rand)]);
      nBins--;
      if (queued[r] !== passes && deficient(r)) {
        queued[r] = passes;
        queue[queueLen++] = r;
      }
    }
    [work, queue] = [queue, work];
    len = queueLen;
  }

  const label = new Uint32Array(n);
  const id = new Int32Array(n).fill(-1);
  const out = { label, nBins, sums: sums.map(() => new Float64Array(nBins)), size: new Uint32Array(nBins), cx: new Float64Array(nBins), cy: new Float64Array(nBins), passes };
  for (let i = 0, b = 0; i < n; i++) {
    const r = find(i);
    if (id[r] < 0) {
      id[r] = b;
      for (let k = 0; k < K; k++) out.sums[k][b] = sums[k][r];
      out.size[b] = size[r];
      out.cx[b] = cx[r];
      out.cy[b] = cy[r];
      b++;
    }
    label[i] = id[r];
  }
  return out;
}
