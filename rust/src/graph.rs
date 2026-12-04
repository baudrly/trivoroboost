//! Delaunay neighbour graph in compressed sparse row form.

use delaunator::{EMPTY, Point, next_halfedge, triangulate};

pub struct Graph {
    /// `targets[offsets[i]..offsets[i + 1]]` are the neighbours of point `i`.
    pub offsets: Vec<u32>,
    pub targets: Vec<u32>,
}

/// Delaunay graph of the points (col, row). Degenerate inputs (fewer than three points, or all
/// collinear) fall back to the chain joining consecutive points, so the graph is always connected.
pub fn delaunay_graph(row: &[u32], col: &[u32]) -> Graph {
    let n = row.len();
    let points: Vec<Point> = row
        .iter()
        .zip(col)
        .map(|(&r, &c)| Point {
            x: f64::from(c),
            y: f64::from(r),
        })
        .collect();
    let tri = triangulate(&points);
    let chain: &[usize] = if tri.triangles.is_empty() {
        &tri.hull
    } else {
        &[]
    };
    let for_each_edge = |visit: &mut dyn FnMut(usize, usize)| {
        for (e, &u) in tri.triangles.iter().enumerate() {
            let v = tri.triangles[next_halfedge(e)];
            visit(u, v);
            if tri.halfedges[e] == EMPTY {
                visit(v, u);
            }
        }
        for w in chain.windows(2) {
            visit(w[0], w[1]);
            visit(w[1], w[0]);
        }
    };
    let mut offsets = vec![0u32; n + 1];
    for_each_edge(&mut |u, _| offsets[u + 1] += 1);
    for i in 0..n {
        offsets[i + 1] += offsets[i];
    }
    let mut cursor = offsets[..n].to_vec();
    let mut targets = vec![0u32; offsets[n] as usize];
    for_each_edge(&mut |u, v| {
        targets[cursor[u] as usize] = v as u32;
        cursor[u] += 1;
    });
    Graph { offsets, targets }
}
