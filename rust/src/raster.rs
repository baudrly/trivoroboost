//! Discrete Voronoi diagram on a grid, by an exact Euclidean distance transform.

use rayon::prelude::*;

const FAR: f64 = 1e20;

/// Lower envelope of the parabolas q -> (q - p)^2 + f[p] (Felzenszwalb & Huttenlocher).
/// Writes the minimum to `out` and the minimising p to `arg`.
fn envelope(f: &[f64], v: &mut [usize], z: &mut [f64], out: &mut [f64], arg: &mut [usize]) {
    let n = f.len();
    let mut k = 0;
    v[0] = 0;
    z[0] = f64::NEG_INFINITY;
    z[1] = f64::INFINITY;
    for q in 1..n {
        let fq = f[q] + (q * q) as f64;
        let s = loop {
            let p = v[k];
            let s = (fq - f[p] - (p * p) as f64) / (2 * (q - p)) as f64;
            if s > z[k] {
                break s;
            }
            k -= 1;
        };
        k += 1;
        v[k] = q;
        z[k] = s;
        z[k + 1] = f64::INFINITY;
    }
    k = 0;
    for q in 0..n {
        while z[k + 1] < q as f64 {
            k += 1;
        }
        let p = v[k];
        out[q] = ((q as f64 - p as f64).powi(2)) + f[p];
        arg[q] = p;
    }
}

/// One separable pass along the rows of a `h` x `w` grid: for every cell, the squared distance to
/// the best source in its row and that source's label.
fn pass(dist: &[f64], label: &[i32], w: usize) -> (Vec<f64>, Vec<i32>) {
    let mut out_dist = vec![0.0; dist.len()];
    let mut out_label = vec![-1; label.len()];
    out_dist
        .par_chunks_mut(w)
        .zip(out_label.par_chunks_mut(w))
        .zip(dist.par_chunks(w).zip(label.par_chunks(w)))
        .for_each_init(
            || (vec![0usize; w], vec![0.0; w + 1], vec![0usize; w]),
            |(v, z, arg), ((od, ol), (d, l))| {
                envelope(d, v, z, od, arg);
                for (o, &a) in ol.iter_mut().zip(arg.iter()) {
                    *o = l[a];
                }
            },
        );
    (out_dist, out_label)
}

fn transpose<T: Copy + Send + Sync>(a: &[T], h: usize, w: usize) -> Vec<T> {
    let mut t = Vec::with_capacity(a.len());
    for x in 0..w {
        t.extend((0..h).map(|y| a[y * w + x]));
    }
    t
}

/// For every cell of a `gh` x `gw` grid laid over the matrix, the index of the nearest point
/// (exact Euclidean distance between cell centres), or -1 when there are no points.
/// With `symmetric`, the lower triangle mirrors the upper one.
pub fn label_grid(
    row: &[u32],
    col: &[u32],
    shape: [usize; 2],
    grid: [usize; 2],
    symmetric: bool,
) -> Vec<i32> {
    let [gh, gw] = grid;
    let (sy, sx) = (gh as f64 / shape[0] as f64, gw as f64 / shape[1] as f64);
    // Columns first, as in the JavaScript implementation, so that ties resolve identically:
    // lay the sites out transposed and sweep its rows.
    let mut dist = vec![FAR; gh * gw];
    let mut site = vec![-1i32; gh * gw];
    for (i, (&r, &c)) in row.iter().zip(col).enumerate() {
        let y = ((f64::from(r) + 0.5) * sy) as usize;
        let x = ((f64::from(c) + 0.5) * sx) as usize;
        dist[x * gh + y] = 0.0;
        site[x * gh + y] = i as i32;
    }
    let (dist, site) = pass(&dist, &site, gh);
    let (_, mut labels) = pass(&transpose(&dist, gw, gh), &transpose(&site, gw, gh), gw);
    if symmetric {
        for y in 1..gh {
            for x in 0..y {
                labels[y * gw + x] = labels[x * gw + y];
            }
        }
    }
    labels
}

/// Area of every point's Voronoi cell in matrix pixels. For symmetric maps only the upper triangle
/// (the region the points describe) is counted.
pub fn cell_areas(
    labels: &[i32],
    n: usize,
    shape: [usize; 2],
    grid: [usize; 2],
    symmetric: bool,
) -> Vec<f64> {
    let [gh, gw] = grid;
    let unit = (shape[0] * shape[1]) as f64 / (gh * gw) as f64;
    let mut area = vec![0.0; n];
    for y in 0..gh {
        for &l in &labels[y * gw + if symmetric { y } else { 0 }..(y + 1) * gw] {
            if l >= 0 {
                area[l as usize] += unit;
            }
        }
    }
    area
}

/// Paint per-point values onto a label grid; cells without a point are NaN.
pub fn paint(labels: &[i32], values: &[f64]) -> Vec<f32> {
    labels
        .par_iter()
        .map(|&l| {
            if l < 0 {
                f32::NAN
            } else {
                values[l as usize] as f32
            }
        })
        .collect()
}

/// The matrix shape itself, shrunk proportionally when a side exceeds `max_side` cells.
pub fn grid_for(shape: [usize; 2], max_side: usize) -> [usize; 2] {
    let zoom = (max_side as f64 / shape[0].max(shape[1]) as f64).min(1.0);
    shape.map(|s| ((s as f64 * zoom).round() as usize).max(1))
}
