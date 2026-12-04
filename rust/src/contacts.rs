//! The point set: non-empty pixels of one or several maps, with their counts.

use crate::Result;
use rayon::prelude::*;

/// Genomic meaning of one matrix axis: bin `i` starts at `start + i * step` on `chrom`.
#[derive(Clone, Debug, PartialEq)]
pub struct Axis {
    pub chrom: String,
    pub start: u64,
    pub step: u64,
}

/// A sparse matrix as read from a file, holding one or more value channels per entry.
#[derive(Default)]
pub struct Coo {
    pub shape: [usize; 2],
    pub row: Vec<u32>,
    pub col: Vec<u32>,
    pub values: Vec<Vec<f64>>,
    /// What the format guarantees about symmetry, if anything.
    pub symmetric: Option<bool>,
    pub axes: Option<[Axis; 2]>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Symmetry {
    /// Trust the format; otherwise fold if the data are one triangle or equal to their transpose.
    Auto,
    Yes,
    No,
}

/// Non-empty pixels sorted by (row, column), with one count vector per channel.
pub struct Contacts {
    pub shape: [usize; 2],
    /// Whether the points are the upper triangle of a symmetric map.
    pub symmetric: bool,
    pub row: Vec<u32>,
    pub col: Vec<u32>,
    pub counts: Vec<Vec<f64>>,
    pub totals: Vec<f64>,
    pub axes: Option<[Axis; 2]>,
}

#[inline]
fn key(r: u32, c: u32) -> u64 {
    u64::from(r) << 32 | u64::from(c)
}

/// Sorted (key, value) pairs of one channel, with duplicates summed and non-positive values dropped.
fn sorted_channel(row: &[u32], col: &[u32], values: &[f64]) -> Vec<(u64, f64)> {
    let mut e: Vec<(u64, f64)> = row
        .iter()
        .zip(col)
        .zip(values)
        .filter(|&(_, &v)| v > 0.0)
        .map(|((&r, &c), &v)| (key(r, c), v))
        .collect();
    if !e.is_sorted_by_key(|p| p.0) {
        e.par_sort_unstable_by_key(|p| p.0);
    }
    e.dedup_by(|b, a| {
        let same = a.0 == b.0;
        if same {
            a.1 += b.1;
        }
        same
    });
    e
}

/// Union of sorted channels: every key present in any channel, with a count per channel (0 if absent).
fn merge(channels: &[Vec<(u64, f64)>]) -> (Vec<u64>, Vec<Vec<f64>>) {
    let mut keys = Vec::with_capacity(channels.iter().map(Vec::len).max().unwrap_or(0));
    let mut counts = vec![Vec::with_capacity(keys.capacity()); channels.len()];
    let mut at = vec![0usize; channels.len()];
    while let Some(k) = channels
        .iter()
        .zip(&at)
        .filter_map(|(c, &i)| c.get(i).map(|p| p.0))
        .min()
    {
        keys.push(k);
        for ((c, i), out) in channels.iter().zip(&mut at).zip(&mut counts) {
            let hit = c.get(*i).filter(|p| p.0 == k);
            out.push(hit.map_or(0.0, |p| p.1));
            *i += usize::from(hit.is_some());
        }
    }
    (keys, counts)
}

/// Assemble the point set from one or more matrices of the same region (their channels are concatenated).
/// Symmetric maps are folded onto their upper triangle: a map given as one triangle is used as is;
/// a full matrix has its lower triangle dropped.
pub fn build_contacts(tables: Vec<Coo>, symmetry: Symmetry) -> Result<Contacts> {
    if let Some(pair) = tables.windows(2).find(|w| w[0].axes != w[1].axes) {
        return Err(format!(
            "the maps cover different regions or resolutions: {:?} and {:?}",
            pair[0].axes, pair[1].axes
        )
        .into());
    }
    let mut shape = [0usize; 2];
    for t in &tables {
        shape = [shape[0].max(t.shape[0]), shape[1].max(t.shape[1])];
    }
    let hint = tables
        .iter()
        .map(|t| t.symmetric)
        .reduce(|a, b| if a == b { a } else { None })
        .flatten();
    let axes = tables.first().and_then(|t| t.axes.clone());
    let channels: Vec<Vec<(u64, f64)>> = tables
        .iter()
        .flat_map(|t| t.values.iter().map(|v| sorted_channel(&t.row, &t.col, v)))
        .collect();
    drop(tables);
    let (keys, counts) = merge(&channels);
    drop(channels);

    let split = |k: u64| ((k >> 32) as u32, k as u32);
    let (mut upper, mut lower) = (0usize, 0usize);
    for &k in &keys {
        let (r, c) = split(k);
        upper += usize::from(r < c);
        lower += usize::from(r > c);
    }
    let one_sided = upper == 0 || lower == 0;
    let fold = match (symmetry, hint) {
        (Symmetry::Yes, _) | (Symmetry::Auto, Some(true)) => true,
        (Symmetry::No, _) | (Symmetry::Auto, Some(false)) => false,
        (Symmetry::Auto, None) => {
            one_sided
                || keys.par_iter().enumerate().all(|(i, &k)| {
                    let (r, c) = split(k);
                    r == c
                        || keys
                            .binary_search(&key(c, r))
                            .is_ok_and(|j| counts.iter().all(|ch| ch[i] == ch[j]))
                })
        }
    };
    if fold {
        shape = [shape[0].max(shape[1]); 2];
    }
    let mut order: Vec<(u64, usize)> = keys
        .iter()
        .enumerate()
        .filter_map(|(i, &k)| {
            let (r, c) = split(k);
            (!fold || one_sided || r <= c)
                .then(|| (if fold { key(r.min(c), r.max(c)) } else { k }, i))
        })
        .collect();
    if fold && lower > 0 {
        order.par_sort_unstable_by_key(|p| p.0);
    }
    let counts: Vec<Vec<f64>> = counts
        .iter()
        .map(|ch| order.iter().map(|&(_, i)| ch[i]).collect())
        .collect();
    Ok(Contacts {
        shape,
        symmetric: fold,
        row: order.iter().map(|&(k, _)| split(k).0).collect(),
        col: order.iter().map(|&(k, _)| split(k).1).collect(),
        totals: counts.iter().map(|c| c.iter().sum()).collect(),
        counts,
        axes,
    })
}

/// Contacts from in-memory dense row-major matrices, one per channel.
pub fn contacts_from_dense(
    matrices: &[&[f64]],
    shape: [usize; 2],
    symmetry: Symmetry,
) -> Result<Contacts> {
    let tables = matrices
        .iter()
        .map(|m| {
            let mut coo = Coo {
                shape,
                values: vec![Vec::new()],
                ..Coo::default()
            };
            for (p, &v) in m.iter().enumerate().filter(|&(_, &v)| v > 0.0) {
                coo.row.push((p / shape[1]) as u32);
                coo.col.push((p % shape[1]) as u32);
                coo.values[0].push(v);
            }
            coo
        })
        .collect();
    build_contacts(tables, symmetry)
}
