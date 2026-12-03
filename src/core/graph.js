import Delaunator from '../../vendor/delaunator.js';

/**
 * Delaunay neighbour graph of the points (col, row) in compressed sparse row form.
 * Degenerate inputs (fewer than three points, or all collinear) fall back to the chain
 * joining consecutive points along their common line, so the graph is always connected.
 * @returns {{offsets: Uint32Array, targets: Uint32Array, triangles: Uint32Array}}
 */
export function delaunayGraph(row, col) {
  const n = row.length;
  const coords = new Float64Array(2 * n);
  for (let i = 0; i < n; i++) {
    coords[2 * i] = col[i];
    coords[2 * i + 1] = row[i];
  }
  const { triangles, halfedges, hull } = n > 1 ? new Delaunator(coords) : { triangles: new Uint32Array(0), halfedges: new Int32Array(0), hull: new Uint32Array(0) };
  const chain = triangles.length ? 0 : hull.length;
  const offsets = new Uint32Array(n + 1);
  const forEachEdge = (visit) => {
    for (let e = 0; e < triangles.length; e++) {
      const u = triangles[e];
      const v = triangles[e % 3 === 2 ? e - 2 : e + 1];
      visit(u, v);
      if (halfedges[e] < 0) visit(v, u);
    }
    for (let i = 1; i < chain; i++) {
      visit(hull[i - 1], hull[i]);
      visit(hull[i], hull[i - 1]);
    }
  };
  forEachEdge((u) => offsets[u + 1]++);
  for (let i = 0; i < n; i++) offsets[i + 1] += offsets[i];
  const targets = new Uint32Array(offsets[n]);
  const cursor = offsets.slice(0, n);
  forEachEdge((u, v) => (targets[cursor[u]++] = v));
  return { offsets, targets, triangles };
}
