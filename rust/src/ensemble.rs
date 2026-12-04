//! Averages over random partitions.

use crate::agglomerate::{Bins, Options, agglomerate};
use crate::contacts::Contacts;
use crate::graph::{Graph, delaunay_graph};
use crate::raster::{cell_areas, grid_for, label_grid, paint};
use rayon::prelude::*;

/// Largest raster side; larger matrices are rasterised at reduced resolution.
pub const MAX_GRID: usize = 4096;

/// What every realisation shares: the Delaunay graph, a discrete Voronoi diagram and the cell areas.
pub struct Geometry {
    pub graph: Graph,
    pub grid: [usize; 2],
    pub labels: Vec<i32>,
    pub areas: Vec<f64>,
}

pub fn prepare(c: &Contacts) -> Geometry {
    let grid = grid_for(c.shape, MAX_GRID);
    let (graph, labels) = rayon::join(
        || delaunay_graph(&c.row, &c.col),
        || label_grid(&c.row, &c.col, c.shape, grid, c.symmetric),
    );
    let areas = cell_areas(&labels, c.row.len(), c.shape, grid, c.symmetric);
    Geometry {
        graph,
        grid,
        labels,
        areas,
    }
}

/// Per-point ensemble means.
pub struct Summary {
    pub runs: u32,
    pub mean_bins: f64,
    /// Contacts per pixel, per channel.
    pub density: Vec<Vec<f64>>,
    /// Depth-normalised log2 ratio of channel 0 over channel 1 (zeros for a single channel).
    pub log_ratio: Vec<f64>,
    /// Standard deviation of the log2 ratio across realisations.
    pub sd: Vec<f64>,
    /// Wald z-score of the ratio.
    pub z: Vec<f64>,
    /// Bin area in pixels.
    pub bin_area: Vec<f64>,
    /// The first partition (seed `seed`).
    pub bins: Bins,
}

impl Summary {
    /// Paint a per-point array onto the matrix grid (`geometry.grid`); empty cells take their Voronoi cell's value.
    pub fn raster(&self, geometry: &Geometry, values: &[f64]) -> Vec<f32> {
        paint(&geometry.labels, values)
    }
}

/// Per-bin statistics of one partition: density per channel, log2 ratio, z and area.
struct RunStats {
    density: Vec<Vec<f64>>,
    log_ratio: Vec<f64>,
    z: Vec<f64>,
    area: Vec<f64>,
}

fn run_stats(bins: &Bins, areas: &[f64], totals: &[f64]) -> RunStats {
    let mut area = vec![0.0; bins.n_bins];
    for (&l, &a) in bins.label.iter().zip(areas) {
        area[l as usize] += a;
    }
    let density = bins
        .sums
        .iter()
        .map(|s| s.iter().zip(&area).map(|(c, a)| c / a).collect())
        .collect();
    let (mut log_ratio, mut z) = (vec![0.0; bins.n_bins], vec![0.0; bins.n_bins]);
    if let [a, b, ..] = &bins.sums[..] {
        let offset = (totals[0] / totals[1]).ln();
        for j in 0..bins.n_bins {
            let d = (a[j] / b[j]).ln() - offset;
            log_ratio[j] = d / std::f64::consts::LN_2;
            z[j] = d / (1.0 / a[j] + 1.0 / b[j]).sqrt();
        }
    }
    RunStats {
        density,
        log_ratio,
        z,
        area,
    }
}

/// Bin `runs` times with seeds `seed`, `seed + 1`, ... and average per point.
/// Realisations run in parallel on the current rayon pool and are folded in seed order, so the
/// result is bit-identical whatever the number of threads.
pub fn run_ensemble(
    geometry: &Geometry,
    c: &Contacts,
    options: &Options,
    runs: u32,
    seed: u32,
) -> Summary {
    let n = c.row.len();
    let mut s = Summary {
        runs,
        mean_bins: 0.0,
        density: vec![vec![0.0; n]; c.counts.len()],
        log_ratio: vec![0.0; n],
        sd: vec![0.0; n],
        z: vec![0.0; n],
        bin_area: vec![0.0; n],
        bins: Bins {
            label: Vec::new(),
            n_bins: 0,
            sums: Vec::new(),
            size: Vec::new(),
            passes: 0,
        },
    };
    let batch = rayon::current_num_threads() as u32;
    for first in (0..runs).step_by(batch as usize) {
        let done: Vec<(Bins, RunStats)> = (first..runs.min(first + batch))
            .into_par_iter()
            .map(|r| {
                let bins = agglomerate(
                    &geometry.graph,
                    &c.row,
                    &c.col,
                    &c.counts,
                    options,
                    seed.wrapping_add(r),
                );
                let stats = run_stats(&bins, &geometry.areas, &c.totals);
                (bins, stats)
            })
            .collect();
        for (bins, stats) in done {
            let per_point = |acc: &mut [f64], per_bin: &[f64]| {
                acc.par_iter_mut()
                    .zip(&bins.label)
                    .for_each(|(a, &l)| *a += per_bin[l as usize])
            };
            for (acc, d) in s.density.iter_mut().zip(&stats.density) {
                per_point(acc, d);
            }
            per_point(&mut s.log_ratio, &stats.log_ratio);
            per_point(&mut s.z, &stats.z);
            per_point(&mut s.bin_area, &stats.area);
            s.sd.par_iter_mut()
                .zip(&bins.label)
                .for_each(|(a, &l)| *a += stats.log_ratio[l as usize].powi(2));
            s.mean_bins += bins.n_bins as f64;
            if s.bins.label.is_empty() {
                s.bins = bins;
            }
        }
    }
    let scale = 1.0 / f64::from(runs);
    for v in s
        .density
        .iter_mut()
        .chain([&mut s.log_ratio, &mut s.z, &mut s.bin_area])
    {
        v.par_iter_mut().for_each(|x| *x *= scale);
    }
    s.sd.par_iter_mut()
        .zip(&s.log_ratio)
        .for_each(|(q, &m)| *q = (*q * scale - m * m).max(0.0).sqrt());
    s.mean_bins *= scale;
    s
}

/// Voronoi-bin one map, or several jointly: geometry, `runs` partitions, and their average.
pub fn voronoi_bin(c: &Contacts, options: &Options, runs: u32, seed: u32) -> (Geometry, Summary) {
    let geometry = prepare(c);
    let summary = run_ensemble(&geometry, c, options, runs, seed);
    (geometry, summary)
}
