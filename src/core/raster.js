const FAR = 1e20;

/** Lower envelope of the parabolas q -> (q - p)^2 + f[p] (Felzenszwalb & Huttenlocher); arg[q] is the minimising p. */
function envelope(f, n, v, z, out, arg) {
  let k = 0;
  v[0] = 0;
  z[0] = -Infinity;
  z[1] = Infinity;
  for (let q = 1; q < n; q++) {
    const fq = f[q] + q * q;
    let s;
    for (;;) {
      const p = v[k];
      s = (fq - f[p] - p * p) / (2 * (q - p));
      if (s > z[k]) break;
      k--;
    }
    v[++k] = q;
    z[k] = s;
    z[k + 1] = Infinity;
  }
  k = 0;
  for (let q = 0; q < n; q++) {
    while (z[k + 1] < q) k++;
    const p = v[k];
    out[q] = (q - p) * (q - p) + f[p];
    arg[q] = p;
  }
}

/**
 * Discrete Voronoi diagram: for every cell of a `gh` x `gw` grid laid over the matrix, the index
 * of the nearest point (exact Euclidean distance between cell centres, O(gh * gw) time).
 * With `symmetric`, the lower triangle mirrors the upper one. Cells are -1 when there are no points.
 * @param {ArrayLike<number>} row
 * @param {ArrayLike<number>} col
 * @param {[number, number]} shape  Matrix shape [rows, cols].
 * @param {[number, number]} grid   Grid shape [gh, gw].
 * @returns {Int32Array}
 */
export function labelGrid(row, col, shape, [gh, gw], symmetric = false) {
  const size = gh * gw;
  const site = new Int32Array(size).fill(-1);
  const sy = gh / shape[0];
  const sx = gw / shape[1];
  for (let i = 0; i < row.length; i++) site[Math.floor((row[i] + 0.5) * sy) * gw + Math.floor((col[i] + 0.5) * sx)] = i;
  const m = Math.max(gh, gw);
  const f = new Float64Array(m);
  const out = new Float64Array(m);
  const arg = new Int32Array(m);
  const v = new Int32Array(m);
  const z = new Float64Array(m + 1);
  const dist = new Float64Array(size);
  const mid = new Int32Array(size);
  for (let x = 0; x < gw; x++) {
    for (let y = 0; y < gh; y++) f[y] = site[y * gw + x] < 0 ? FAR : 0;
    envelope(f, gh, v, z, out, arg);
    for (let y = 0; y < gh; y++) {
      dist[y * gw + x] = out[y];
      mid[y * gw + x] = site[arg[y] * gw + x];
    }
  }
  for (let y = 0; y < gh; y++) {
    const base = y * gw;
    for (let x = 0; x < gw; x++) f[x] = dist[base + x];
    envelope(f, gw, v, z, out, arg);
    for (let x = 0; x < gw; x++) site[base + x] = mid[base + arg[x]];
  }
  if (symmetric) for (let y = 1; y < gh; y++) for (let x = 0; x < y; x++) site[y * gw + x] = site[x * gw + y];
  return site;
}

/**
 * Area of every point's Voronoi cell in matrix pixels, measured on a label grid.
 * For symmetric maps only the upper triangle (the region the points describe) is counted.
 */
export function cellAreas(labels, n, shape, [gh, gw], symmetric = false) {
  const area = new Float64Array(n);
  const unit = (shape[0] * shape[1]) / (gh * gw);
  for (let y = 0; y < gh; y++) for (let x = symmetric ? y : 0; x < gw; x++) if (labels[y * gw + x] >= 0) area[labels[y * gw + x]] += unit;
  return area;
}

/** Paint per-point values onto a label grid; cells without a point are NaN. */
export function paint(labels, values, out = new Float32Array(labels.length)) {
  for (let p = 0; p < labels.length; p++) out[p] = labels[p] < 0 ? NaN : values[labels[p]];
  return out;
}

/** Largest grid, capped at `maxSide` cells per side, that resolves the matrix at an integer zoom when it fits. */
export function gridFor(shape, target, maxSide = 4096) {
  const big = Math.max(shape[0], shape[1]);
  const zoom = big >= target ? Math.min(1, maxSide / big) : Math.ceil(target / big);
  return [Math.max(1, Math.round(shape[0] * zoom)), Math.max(1, Math.round(shape[1] * zoom))];
}
