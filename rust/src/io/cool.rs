//! Cooler `.cool` and `.mcool` files (HDF5), read without the HDF5 C library.

use super::{Description, Query, Source, bin_span, find_chrom, is_url};
use crate::Result;
use crate::contacts::Coo;
use hdf5_reader::messages::datatype::Datatype;
use hdf5_reader::{Dataset, Hdf5File, SliceInfo, SliceInfoElem};

/// Elements `[start, end)` of a 1-D numeric dataset of any integer or float type, as f64.
fn numbers(ds: &Dataset, start: u64, end: u64) -> Result<Vec<f64>> {
    let sel = SliceInfo {
        selections: vec![SliceInfoElem::Slice {
            start,
            end,
            step: 1,
        }],
    };
    macro_rules! as_f64 {
        ($t:ty) => {
            ds.read_slice::<$t>(&sel)?
                .iter()
                .map(|&v| v as f64)
                .collect()
        };
    }
    Ok(match ds.dtype() {
        Datatype::FixedPoint {
            size: 8,
            signed: true,
            ..
        } => as_f64!(i64),
        Datatype::FixedPoint {
            size: 8,
            signed: false,
            ..
        } => as_f64!(u64),
        Datatype::FixedPoint {
            size: 4,
            signed: true,
            ..
        } => as_f64!(i32),
        Datatype::FixedPoint {
            size: 4,
            signed: false,
            ..
        } => as_f64!(u32),
        Datatype::FixedPoint {
            size: 2,
            signed: true,
            ..
        } => as_f64!(i16),
        Datatype::FixedPoint {
            size: 2,
            signed: false,
            ..
        } => as_f64!(u16),
        Datatype::FixedPoint {
            size: 1,
            signed: true,
            ..
        } => as_f64!(i8),
        Datatype::FixedPoint {
            size: 1,
            signed: false,
            ..
        } => as_f64!(u8),
        Datatype::FloatingPoint { size: 4, .. } => as_f64!(f32),
        Datatype::FloatingPoint { size: 8, .. } => as_f64!(f64),
        other => {
            return Err(format!("dataset {} has a non-numeric type {other:?}", ds.name()).into());
        }
    })
}

fn all(ds: &Dataset) -> Result<Vec<f64>> {
    numbers(ds, 0, ds.shape()[0])
}

/// One resolution of a cooler: its group and the tables needed to locate pixels.
struct Cooler<'a> {
    file: &'a Hdf5File,
    root: String,
    step: u64,
    upper: bool,
    chroms: Vec<(String, u64)>,
    chrom_offset: Vec<u64>,
}

/// Resolutions stored in a multi-resolution file (empty for a single-resolution one).
fn resolutions(file: &Hdf5File) -> Vec<u64> {
    let mut found: Vec<u64> = file
        .group("/resolutions")
        .and_then(|g| g.member_names())
        .map(|(groups, _)| groups.iter().filter_map(|n| n.parse().ok()).collect())
        .unwrap_or_default();
    found.sort_unstable();
    found
}

impl<'a> Cooler<'a> {
    fn open(file: &'a Hdf5File, group: Option<&str>, resolution: Option<u64>) -> Result<Self> {
        let available = resolutions(file);
        let root = match (group, resolution) {
            (Some(g), _) => g.trim_end_matches('/').to_string(),
            (None, _) if available.is_empty() => String::new(),
            (None, Some(r)) if available.contains(&r) => format!("/resolutions/{r}"),
            (None, r) => {
                return Err(format!(
                    "multi-resolution file: choose a resolution among {available:?}{}",
                    r.map_or(String::new(), |r| format!(" ({r} is not stored)"))
                )
                .into());
            }
        };
        let group = file.group(if root.is_empty() { "/" } else { &root })?;
        let step = group
            .attribute("bin-size")
            .and_then(|a| a.read_as_f64())
            .map_err(|_| "coolers with variable bin sizes are not supported")?
            as u64;
        if resolution.is_some_and(|r| r != step) {
            return Err(format!(
                "the file holds {step} bp bins, not the requested {} bp",
                resolution.unwrap()
            )
            .into());
        }
        let upper = group
            .attribute("storage-mode")
            .and_then(|a| a.read_string())
            .map_or(true, |m| m == "symmetric-upper");
        let names = file
            .dataset(&format!("{root}/chroms/name"))?
            .read_strings()?;
        let lengths = all(&file.dataset(&format!("{root}/chroms/length"))?)?;
        let chrom_offset = all(&file.dataset(&format!("{root}/indexes/chrom_offset"))?)?
            .iter()
            .map(|&v| v as u64)
            .collect();
        Ok(Cooler {
            file,
            root,
            step,
            upper,
            chroms: names
                .into_iter()
                .zip(lengths.iter().map(|&l| l as u64))
                .collect(),
            chrom_offset,
        })
    }

    /// Pixels with a row bin in `rows` and a column bin in `cols`, as (row bin, column bin, count).
    fn pixels(
        &self,
        rows: (u64, u64),
        cols: (u64, u64),
        mut emit: impl FnMut(u64, u64, f64),
    ) -> Result<()> {
        let ds = |name: &str| self.file.dataset(&format!("{}/{name}", self.root));
        let offsets = numbers(&ds("indexes/bin1_offset")?, rows.0, rows.1 + 1)?;
        let (first, last) = (offsets[0] as u64, offsets[offsets.len() - 1] as u64);
        let bin2 = numbers(&ds("pixels/bin2_id")?, first, last)?;
        let count = numbers(&ds("pixels/count")?, first, last)?;
        for (i, w) in offsets.windows(2).enumerate() {
            for p in (w[0] as u64 - first) as usize..(w[1] as u64 - first) as usize {
                let b2 = bin2[p] as u64;
                if b2 >= cols.0 && b2 < cols.1 {
                    emit(rows.0 + i as u64, b2, count[p]);
                }
            }
        }
        Ok(())
    }
}

/// Memory-map a local file; fetch a remote one whole.
fn open(path: &str) -> Result<Hdf5File> {
    Ok(if is_url(path) {
        Hdf5File::from_vec(Source::open(path)?.all()?.into_owned())?
    } else {
        Hdf5File::open(path)?
    })
}

pub fn read(path: &str, group: Option<&str>, query: &Query) -> Result<Coo> {
    let file = open(path)?;
    let c = Cooler::open(&file, group, query.resolution)?;
    let mut coo = Coo {
        values: vec![Vec::new()],
        ..Coo::default()
    };
    let push = |coo: &mut Coo, r: u64, col: u64, v: f64| {
        coo.row.push(r as u32);
        coo.col.push(col as u32);
        coo.values[0].push(v);
    };
    let Some((r1, r2, same)) = query.regions() else {
        let n = *c.chrom_offset.last().ok_or("empty bin table")?;
        c.pixels((0, n), (0, n), |r, col, v| push(&mut coo, r, col, v))?;
        coo.shape = [n as usize; 2];
        coo.symmetric = c.upper.then_some(true);
        return Ok(coo);
    };
    let span = |r: &super::Region| -> Result<_> {
        let i = find_chrom(&c.chroms, r)?;
        let (lo, hi, axis) = bin_span(r, c.chroms[i].1, c.step)?;
        Ok((c.chrom_offset[i] + lo, c.chrom_offset[i] + hi, axis))
    };
    let (a, b) = (span(r1)?, span(r2)?);
    if !same && a.0 < b.1 && b.0 < a.1 {
        return Err("the two regions overlap; use a single region for a symmetric extract".into());
    }
    c.pixels((a.0, a.1), (b.0, b.1), |r, col, v| {
        push(&mut coo, r - a.0, col - b.0, v)
    })?;
    if !same && c.upper {
        c.pixels((b.0, b.1), (a.0, a.1), |r, col, v| {
            push(&mut coo, col - a.0, r - b.0, v)
        })?;
    }
    coo.shape = [(a.1 - a.0) as usize, (b.1 - b.0) as usize];
    coo.symmetric = if same {
        c.upper.then_some(true)
    } else {
        Some(false)
    };
    coo.axes = Some([a.2, b.2]);
    Ok(coo)
}

pub fn describe(path: &str, group: Option<&str>) -> Result<Description> {
    let file = open(path)?;
    let available = resolutions(&file);
    let c = Cooler::open(
        &file,
        group,
        if group.is_some() {
            None
        } else {
            available.first().copied()
        },
    )?;
    Ok(Description {
        format: if available.is_empty() {
            "cool"
        } else {
            "mcool"
        },
        resolutions: if available.is_empty() || group.is_some() {
            vec![c.step]
        } else {
            available
        },
        chroms: c.chroms,
    })
}
