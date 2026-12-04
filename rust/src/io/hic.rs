//! Juicer `.hic` files, versions 6 to 9, local or over HTTP range requests.

use super::{Description, Query, Source, bin_span, find_chrom};
use crate::Result;
use crate::contacts::Coo;
use rayon::prelude::*;
use std::collections::HashMap;
use std::io::Read;

/// Little-endian cursor; running off the end is an error, which callers use to ask for more bytes.
struct Cursor<'a> {
    bytes: &'a [u8],
    at: usize,
}

const SHORT: &str = "unexpected end of data";

macro_rules! reader {
    ($name:ident, $t:ty) => {
        fn $name(&mut self) -> Result<$t> {
            const N: usize = std::mem::size_of::<$t>();
            let b = self.bytes.get(self.at..self.at + N).ok_or(SHORT)?;
            self.at += N;
            Ok(<$t>::from_le_bytes(b.try_into()?))
        }
    };
}

impl Cursor<'_> {
    reader!(u8, u8);
    reader!(i16, i16);
    reader!(i32, i32);
    reader!(i64, i64);
    reader!(f32, f32);

    fn string(&mut self) -> Result<String> {
        let rest = self.bytes.get(self.at..).ok_or(SHORT)?;
        let len = rest.iter().position(|&b| b == 0).ok_or(SHORT)?;
        self.at += len + 1;
        Ok(String::from_utf8_lossy(&rest[..len]).into_owned())
    }

    fn skip(&mut self, n: usize) -> Result<()> {
        self.at += n;
        if self.at > self.bytes.len() {
            Err(SHORT.into())
        } else {
            Ok(())
        }
    }
}

/// Parse a structure of unknown length at `offset`, fetching more bytes until it fits.
fn parse<T>(source: &Source, offset: u64, parser: impl Fn(&mut Cursor) -> Result<T>) -> Result<T> {
    let mut len = 1 << 16;
    loop {
        let bytes = source.read(offset, len)?;
        match parser(&mut Cursor {
            bytes: &bytes,
            at: 0,
        }) {
            Err(e) if e.to_string() == SHORT && bytes.len() == len => len *= 4,
            done => return done,
        }
    }
}

struct Header {
    version: i32,
    footer: u64,
    chroms: Vec<(String, u64)>,
    resolutions: Vec<u64>,
}

fn header(source: &Source) -> Result<Header> {
    parse(source, 0, |c| {
        if c.string()? != "HIC" {
            return Err("not a .hic file".into());
        }
        let version = c.i32()?;
        if !(6..=9).contains(&version) {
            return Err(format!(".hic version {version} is not supported (6 to 9 are)").into());
        }
        let footer = c.i64()? as u64;
        c.string()?;
        if version > 8 {
            c.skip(16)?;
        }
        for _ in 0..2 * c.i32()? {
            c.string()?;
        }
        let chroms = (0..c.i32()?)
            .map(|_| {
                Ok((
                    c.string()?,
                    if version > 8 {
                        c.i64()? as u64
                    } else {
                        c.i32()? as u64
                    },
                ))
            })
            .collect::<Result<_>>()?;
        let resolutions = (0..c.i32()?)
            .map(|_| Ok(c.i32()? as u64))
            .collect::<Result<_>>()?;
        Ok(Header {
            version,
            footer,
            chroms,
            resolutions,
        })
    })
}

/// File position of every chromosome-pair matrix, keyed `"i_j"`.
fn master_index(source: &Source, h: &Header) -> Result<HashMap<String, u64>> {
    parse(source, h.footer, |c| {
        c.skip(if h.version > 8 { 8 } else { 4 })?;
        (0..c.i32()?)
            .map(|_| {
                let entry = (c.string()?, c.i64()? as u64);
                c.skip(4)?;
                Ok(entry)
            })
            .collect()
    })
}

/// The block layout of one chromosome pair at one resolution.
struct Zoom {
    block_bins: u64,
    block_columns: u64,
    blocks: HashMap<u64, (u64, usize)>,
}

/// Walk the per-resolution headers of a matrix record and load the block index of `resolution`.
fn zoom(source: &Source, position: u64, resolution: u64) -> Result<Option<Zoom>> {
    let count = Cursor {
        bytes: &source.read(position + 8, 4)?,
        at: 0,
    }
    .i32()?;
    let mut at = position + 12;
    for _ in 0..count {
        let bytes = source.read(at, 128)?;
        let mut c = Cursor {
            bytes: &bytes,
            at: 0,
        };
        let unit = c.string()?;
        c.skip(20)?;
        let (bin_size, block_bins, block_columns, n) = (
            c.i32()? as u64,
            c.i32()? as u64,
            c.i32()? as u64,
            c.i32()? as usize,
        );
        at += c.at as u64;
        if unit == "BP" && bin_size == resolution {
            let bytes = source.read(at, 16 * n)?;
            let mut c = Cursor {
                bytes: &bytes,
                at: 0,
            };
            let blocks = (0..n)
                .map(|_| Ok((c.i32()? as u64, (c.i64()? as u64, c.i32()? as usize))))
                .collect::<Result<_>>()?;
            return Ok(Some(Zoom {
                block_bins,
                block_columns,
                blocks,
            }));
        }
        at += 16 * n as u64;
    }
    Ok(None)
}

/// Numbers of the blocks that can hold records with x in `xs` and y in `ys` (inclusive bin ranges).
/// Version 9 lays intra-chromosomal blocks out along the diagonal; everything else uses a square grid.
fn block_numbers(z: &Zoom, xs: (u64, u64), ys: (u64, u64), diagonal: bool) -> Vec<u64> {
    let b = z.block_bins;
    if !diagonal {
        return (ys.0 / b..=ys.1 / b)
            .flat_map(|row| (xs.0 / b..=xs.1 / b).map(move |col| row * z.block_columns + col))
            .collect();
    }
    let depth = |x: u64, y: u64| {
        (1.0 + x.abs_diff(y) as f64 / std::f64::consts::SQRT_2 / b as f64).log2() as u64
    };
    let (d1, d2) = (depth(xs.0, ys.1), depth(xs.1, ys.0));
    let crosses_diagonal = (xs.0 > ys.1 && xs.1 < ys.0) || (xs.1 > ys.0 && xs.0 < ys.1);
    let nearer = if crosses_diagonal { 0 } else { d1.min(d2) };
    let pads = (xs.0 + ys.0) / 2 / b..=(xs.1 + ys.1) / 2 / b + 1;
    (nearer..=d1.max(d2) + 1)
        .flat_map(|d| pads.clone().map(move |pad| d * z.block_columns + pad))
        .collect()
}

/// Decode one compressed block into (x bin, y bin, count) records.
fn block(source: &Source, position: (u64, usize), version: i32) -> Result<Vec<(u32, u32, f32)>> {
    let mut raw = Vec::new();
    flate2::read::ZlibDecoder::new(&source.read(position.0, position.1)?[..])
        .read_to_end(&mut raw)?;
    let mut c = Cursor { bytes: &raw, at: 0 };
    let n = c.i32()? as usize;
    let mut records = Vec::with_capacity(n);
    if version < 7 {
        for _ in 0..n {
            records.push((c.i32()? as u32, c.i32()? as u32, c.f32()?));
        }
        return Ok(records);
    }
    let (x0, y0) = (c.i32()?, c.i32()?);
    let short_count = c.u8()? == 0;
    let (short_x, short_y) = if version > 8 {
        (c.u8()? == 0, c.u8()? == 0)
    } else {
        (true, true)
    };
    let value = |c: &mut Cursor| -> Result<f32> {
        if short_count {
            c.i16().map(f32::from)
        } else {
            c.f32()
        }
    };
    let int = |c: &mut Cursor, short: bool| -> Result<i32> {
        if short {
            c.i16().map(i32::from)
        } else {
            c.i32()
        }
    };
    match c.u8()? {
        1 => {
            for _ in 0..int(&mut c, short_y)? {
                let y = y0 + int(&mut c, short_y)?;
                for _ in 0..int(&mut c, short_x)? {
                    let x = x0 + int(&mut c, short_x)?;
                    records.push((x as u32, y as u32, value(&mut c)?));
                }
            }
        }
        2 => {
            let points = c.i32()?;
            let width = i32::from(c.i16()?);
            for i in 0..points {
                let v = if short_count {
                    Some(c.i16()?).filter(|&s| s != i16::MIN).map(f32::from)
                } else {
                    Some(c.f32()?).filter(|f| !f.is_nan())
                };
                records.extend(v.map(|v| ((x0 + i % width) as u32, (y0 + i / width) as u32, v)));
            }
        }
        other => return Err(format!("unknown .hic block type {other}").into()),
    }
    Ok(records)
}

struct Hic<'a> {
    source: &'a Source,
    header: Header,
    index: HashMap<String, u64>,
    resolution: u64,
}

impl Hic<'_> {
    /// Records of chromosomes `i <= j` (file indices) with x in `xs` and y in `ys`, plus, on one
    /// chromosome, those with x in `ys` and y in `xs`. Ranges are inclusive, in bins.
    fn records(
        &self,
        i: usize,
        j: usize,
        xs: (u64, u64),
        ys: (u64, u64),
    ) -> Result<Vec<(u32, u32, f32)>> {
        let Some(&position) = self.index.get(&format!("{i}_{j}")) else {
            return Ok(Vec::new());
        };
        let Some(z) = zoom(self.source, position, self.resolution)? else {
            return Err(format!(
                "resolution {} is not stored (available: {:?})",
                self.resolution, self.header.resolutions
            )
            .into());
        };
        let diagonal = i == j && self.header.version > 8;
        let mut wanted = block_numbers(&z, xs, ys, diagonal);
        if i == j && xs != ys {
            wanted.extend(block_numbers(&z, ys, xs, diagonal));
        }
        wanted.sort_unstable();
        wanted.dedup();
        let inside = |v: u32, r: (u64, u64)| u64::from(v) >= r.0 && u64::from(v) <= r.1;
        let blocks: Vec<Vec<(u32, u32, f32)>> = wanted
            .par_iter()
            .filter_map(|n| z.blocks.get(n))
            .map(|&p| {
                let mut records = block(self.source, p, self.header.version)?;
                // Within a chromosome only the x <= y triangle is meaningful (as in Juicer and hictk).
                records.retain(|&(x, y, _)| {
                    if i == j {
                        x <= y
                            && ((inside(x, xs) && inside(y, ys))
                                || (inside(x, ys) && inside(y, xs)))
                    } else {
                        inside(x, xs) && inside(y, ys)
                    }
                });
                Ok(records)
            })
            .collect::<Result<_>>()?;
        Ok(blocks.concat())
    }
}

pub fn read(source: &Source, query: &Query) -> Result<Coo> {
    let header = header(source)?;
    let hic = Hic {
        source,
        index: master_index(source, &header)?,
        resolution: query.resolution()?,
        header,
    };
    let step = hic.resolution;
    let mut coo = Coo {
        values: vec![Vec::new()],
        ..Coo::default()
    };
    let push = |coo: &mut Coo, r: u64, c: u64, v: f32| {
        coo.row.push(r as u32);
        coo.col.push(c as u32);
        coo.values[0].push(f64::from(v));
    };
    let Some((r1, r2, same)) = query.regions() else {
        // Whole genome: chromosomes side by side, skipping the low-resolution "All" pseudo-chromosome.
        let real: Vec<usize> = (0..hic.header.chroms.len())
            .filter(|&i| !hic.header.chroms[i].0.eq_ignore_ascii_case("all"))
            .collect();
        let mut offset = HashMap::new();
        let mut total = 0u64;
        for &i in &real {
            offset.insert(i, total);
            total += hic.header.chroms[i].1.div_ceil(step);
        }
        for (a, &i) in real.iter().enumerate() {
            for &j in &real[a..] {
                let whole = |k: usize| (0, hic.header.chroms[k].1.div_ceil(step).saturating_sub(1));
                for (x, y, v) in hic.records(i, j, whole(i), whole(j))? {
                    let (r, c) = (offset[&i] + u64::from(x), offset[&j] + u64::from(y));
                    push(&mut coo, r.min(c), r.max(c), v);
                }
            }
        }
        coo.shape = [total as usize; 2];
        coo.symmetric = Some(true);
        return Ok(coo);
    };
    let (i1, i2) = (
        find_chrom(&hic.header.chroms, r1)?,
        find_chrom(&hic.header.chroms, r2)?,
    );
    let (a, b) = (
        bin_span(r1, hic.header.chroms[i1].1, step)?,
        bin_span(r2, hic.header.chroms[i2].1, step)?,
    );
    if !same && i1 == i2 && a.0 < b.1 && b.0 < a.1 {
        return Err("the two regions overlap; use a single region for a symmetric extract".into());
    }
    let (rows, cols) = ((a.0, a.1 - 1), (b.0, b.1 - 1));
    let inside = |v: u64, r: (u64, u64)| v >= r.0 && v <= r.1;
    // In the file, x runs along the chromosome with the lower index.
    let flipped = i1 > i2;
    let (xs, ys) = if flipped { (cols, rows) } else { (rows, cols) };
    for (x, y, v) in hic.records(i1.min(i2), i1.max(i2), xs, ys)? {
        let (x, y) = (u64::from(x), u64::from(y));
        let (r, c) = if flipped || !(inside(x, rows) && inside(y, cols)) {
            (y, x)
        } else {
            (x, y)
        };
        if same {
            push(&mut coo, r.min(c) - a.0, r.max(c) - a.0, v);
        } else {
            push(&mut coo, r - a.0, c - b.0, v);
        }
    }
    coo.shape = [(a.1 - a.0) as usize, (b.1 - b.0) as usize];
    coo.symmetric = Some(same);
    coo.axes = Some([a.2, b.2]);
    Ok(coo)
}

pub fn describe(source: &Source) -> Result<Description> {
    let h = header(source)?;
    Ok(Description {
        format: "hic",
        resolutions: h.resolutions,
        chroms: h
            .chroms
            .into_iter()
            .filter(|c| !c.0.eq_ignore_ascii_case("all"))
            .collect(),
    })
}
