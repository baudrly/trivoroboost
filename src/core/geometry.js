import { delaunayGraph } from './graph.js';
import { labelGrid, cellAreas, gridFor } from './raster.js';

/**
 * Geometry shared by every realisation: the Delaunay graph, a discrete Voronoi diagram on a grid of
 * roughly `target` cells per side (never coarser than the matrix unless it exceeds 4096), and cell areas.
 */
export function prepare(contacts, target = 1) {
  const { row, col, shape, symmetric } = contacts;
  const grid = gridFor(shape, target);
  const labels = labelGrid(row, col, shape, grid, symmetric);
  return { graph: delaunayGraph(row, col), grid, labels, areas: cellAreas(labels, row.length, shape, grid, symmetric) };
}
