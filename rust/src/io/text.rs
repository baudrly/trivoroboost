//! Delimited text: dense matrices, sparse triplets, bedGraph2, 4DN pairs and HiC-Pro matrices.

use super::{Query, Region, Source, bin_span, same_chrom};
use crate::Result;
use crate::contacts::Coo;
use std::collections::HashMap;

/// Rows of numbers. Lines holding any non-numeric token (headers, comments) are skipped.
struct Table {
    values: Vec<f64>,
    /// End offset in `values` of every row.
    ends: Vec<usize>,
}

fn is_separator(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b',' | b';' | b'\r')
}

fn tokenize(text: &[u8]) -> Table {
    let mut t = Table {
        values: Vec::new(),
        ends: Vec::new(),
    };
    for line in text.split(|&b| b == b'\n') {
        let start = t.values.len();
        let numeric = line
            .split(|&b| is_separator(b))
            .filter(|tok| !tok.is_empty())
            .all(|tok| {
                let parsed = std::str::from_utf8(tok)
                    .ok()
                    .and_then(|s| s.parse::<f64>().ok());
                t.values.extend(parsed);
                parsed.is_some()
            });
        if !numeric {
            t.values.truncate(start);
        } else if t.values.len() > start {
            t.ends.push(t.values.len());
        }
    }
    t
}

/// Dense matrix, `row col value`, or `row col valueA valueB`; a first `rows cols nnz` line
/// (hicstuff/GRAAL) that bounds every coordinate gives the shape.
fn numeric(t: &Table) -> Coo {
    let rows = t.ends.len();
    let width = t.ends.first().copied().unwrap_or(0);
    let uniform = t
        .ends
        .iter()
        .enumerate()
        .all(|(r, &e)| e == (r + 1) * width);
    if !uniform || !(width == 3 || width == 4) || width == rows {
        let mut coo = Coo {
            values: vec![Vec::new()],
            ..Coo::default()
        };
        let mut start = 0;
        for (r, &end) in t.ends.iter().enumerate() {
            coo.shape[1] = coo.shape[1].max(end - start);
            for (c, &v) in t.values[start..end]
                .iter()
                .enumerate()
                .filter(|&(_, &v)| v > 0.0)
            {
                coo.row.push(r as u32);
                coo.col.push(c as u32);
                coo.values[0].push(v);
            }
            start = end;
        }
        coo.shape[0] = rows;
        return coo;
    }
    let entries = || t.values.chunks_exact(width);
    let header = width == 3
        && rows > 1
        && t.values[2] == (rows - 1) as f64
        && entries()
            .skip(1)
            .all(|e| e[0] < t.values[0] && e[1] < t.values[1]);
    let mut coo = Coo {
        values: vec![Vec::new(); width - 2],
        ..Coo::default()
    };
    if header {
        coo.shape = [t.values[0] as usize, t.values[1] as usize];
    }
    for e in entries().skip(usize::from(header)) {
        coo.row.push(e[0] as u32);
        coo.col.push(e[1] as u32);
        for (channel, &v) in coo.values.iter_mut().zip(&e[2..]) {
            channel.push(v);
        }
        if !header {
            coo.shape = [
                coo.shape[0].max(e[0] as usize + 1),
                coo.shape[1].max(e[1] as usize + 1),
            ];
        }
    }
    coo
}

/// Bins records given in genomic coordinates, for one region pair or for the whole genome.
struct Binner<'a> {
    step: u64,
    regions: Option<(&'a Region, &'a Region, bool)>,
    /// Known chromosome sizes, in file order.
    sizes: Vec<(String, u64)>,
    ids: HashMap<String, u32>,
    /// (chromosome id, bin, chromosome id, bin, value); ids are unused when a region is set.
    records: Vec<(u32, u64, u32, u64, f64)>,
    /// Largest coordinate seen per chromosome id, standing in for a missing size.
    extent: Vec<u64>,
}

impl<'a> Binner<'a> {
    fn new(step: u64, query: &'a Query) -> Self {
        Binner {
            step,
            regions: query.regions(),
            sizes: Vec::new(),
            ids: HashMap::new(),
            records: Vec::new(),
            extent: Vec::new(),
        }
    }

    fn id(&mut self, chrom: &str) -> u32 {
        if let Some(&id) = self.ids.get(chrom) {
            return id;
        }
        self.extent.push(0);
        self.ids.insert(chrom.to_string(), self.ids.len() as u32);
        self.ids.len() as u32 - 1
    }

    /// Declare a chromosome and its size (also fixes the genome-wide order).
    fn size(&mut self, chrom: &str, size: u64) {
        self.id(chrom);
        self.sizes.push((chrom.to_string(), size));
    }

    fn push(&mut self, c1: &str, p1: u64, c2: &str, p2: u64, value: f64) {
        let step = self.step;
        // Like the binned formats, a region takes every bin it touches.
        let within = |r: &Region, c: &str, p: u64| {
            same_chrom(&r.chrom, c)
                && p / step >= r.start / step
                && r.end.is_none_or(|e| p / step < e.div_ceil(step))
        };
        if let Some((r1, r2, _)) = self.regions {
            let direct = within(r1, c1, p1) && within(r2, c2, p2);
            if !direct && !(within(r1, c2, p2) && within(r2, c1, p1)) {
                return;
            }
            let (p1, p2) = if direct { (p1, p2) } else { (p2, p1) };
            let (i1, i2) = (self.id(&r1.chrom), self.id(&r2.chrom));
            self.extent[i1 as usize] = self.extent[i1 as usize].max(p1 + 1);
            self.extent[i2 as usize] = self.extent[i2 as usize].max(p2 + 1);
            self.records
                .push((0, p1 / self.step, 0, p2 / self.step, value));
        } else {
            let (i1, i2) = (self.id(c1), self.id(c2));
            self.extent[i1 as usize] = self.extent[i1 as usize].max(p1 + 1);
            self.extent[i2 as usize] = self.extent[i2 as usize].max(p2 + 1);
            self.records
                .push((i1, p1 / self.step, i2, p2 / self.step, value));
        }
    }

    fn length(&self, chrom: &str) -> u64 {
        self.sizes
            .iter()
            .find(|s| same_chrom(&s.0, chrom))
            .map_or_else(
                || self.ids.get(chrom).map_or(0, |&i| self.extent[i as usize]),
                |s| s.1,
            )
    }

    fn finish(self) -> Result<Coo> {
        let mut coo = Coo {
            values: vec![Vec::with_capacity(self.records.len())],
            ..Coo::default()
        };
        if let Some((r1, r2, same)) = self.regions {
            let (a, b) = (
                bin_span(r1, self.length(&r1.chrom), self.step)?,
                bin_span(r2, self.length(&r2.chrom), self.step)?,
            );
            for &(_, b1, _, b2, v) in &self.records {
                let (r, c) = (b1 - a.0, b2 - b.0);
                coo.row.push(if same { r.min(c) } else { r } as u32);
                coo.col.push(if same { r.max(c) } else { c } as u32);
                coo.values[0].push(v);
            }
            coo.shape = [(a.1 - a.0) as usize, (b.1 - b.0) as usize];
            coo.symmetric = Some(same);
            coo.axes = Some([a.2, b.2]);
            return Ok(coo);
        }
        // Whole genome: chromosomes side by side in declared order, then in order of appearance.
        let mut order: Vec<&str> = self.sizes.iter().map(|s| s.0.as_str()).collect();
        let mut seen: Vec<(&str, u32)> = self.ids.iter().map(|(k, &v)| (k.as_str(), v)).collect();
        seen.sort_unstable_by_key(|s| s.1);
        order.extend(
            seen.iter()
                .map(|s| s.0)
                .filter(|c| !self.sizes.iter().any(|s| s.0 == *c)),
        );
        let mut offset = vec![0u64; self.ids.len()];
        let mut total = 0;
        for chrom in order {
            offset[self.ids[chrom] as usize] = total;
            total += self.length(chrom).div_ceil(self.step);
        }
        for &(i1, b1, i2, b2, v) in &self.records {
            let (r, c) = (offset[i1 as usize] + b1, offset[i2 as usize] + b2);
            coo.row.push(r.min(c) as u32);
            coo.col.push(r.max(c) as u32);
            coo.values[0].push(v);
        }
        coo.shape = [total as usize; 2];
        coo.symmetric = Some(true);
        Ok(coo)
    }
}

fn fields(line: &str) -> Vec<&str> {
    line.split_ascii_whitespace().collect()
}

fn data_lines(text: &str) -> impl Iterator<Item = &str> {
    text.lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
}

fn bad_line(line: &str) -> crate::Error {
    format!(
        "cannot read line '{}'",
        line.chars().take(80).collect::<String>()
    )
    .into()
}

/// `chrom1 start1 end1 chrom2 start2 end2 count`; the bin size is taken from the first line.
fn bg2(text: &str, query: &Query) -> Result<Coo> {
    let first = fields(data_lines(text).next().ok_or("empty file")?);
    let step = first[2].parse::<u64>()? - first[1].parse::<u64>()?;
    if query.resolution.is_some_and(|r| r != step) {
        return Err(format!(
            "the file holds {step} bp bins, not the requested {} bp",
            query.resolution.unwrap()
        )
        .into());
    }
    let mut binner = Binner::new(step, query);
    for line in data_lines(text) {
        let f = fields(line);
        let parsed = (|| {
            Some((
                f.get(1)?.parse().ok()?,
                f.get(4)?.parse().ok()?,
                f.get(6)?.parse().ok()?,
            ))
        })();
        let (p1, p2, v): (u64, u64, f64) = parsed.ok_or_else(|| bad_line(line))?;
        binner.push(f[0], p1, f[3], p2, v);
    }
    binner.finish()
}

/// 4DN pairs: one read pair per line, binned at the requested resolution.
fn pairs(text: &str, query: &Query) -> Result<Coo> {
    let mut binner = Binner::new(query.resolution()?, query);
    let mut columns = [1, 2, 3, 4];
    for line in text.lines().take_while(|l| l.starts_with('#')) {
        let f = fields(line);
        match f[0] {
            "#chromsize:" if f.len() == 3 => binner.size(f[1], f[2].parse()?),
            "#columns:" => {
                for (slot, name) in columns.iter_mut().zip(["chr1", "pos1", "chr2", "pos2"]) {
                    *slot = f[1..]
                        .iter()
                        .position(|c| *c == name)
                        .ok_or_else(|| format!("the #columns header lacks {name}"))?;
                }
            }
            _ => {}
        }
    }
    for line in data_lines(text) {
        let f = fields(line);
        let get = |i: usize| f.get(columns[i]).copied();
        let parsed = (|| {
            Some((
                get(0)?,
                get(1)?.parse::<u64>().ok()?,
                get(2)?,
                get(3)?.parse::<u64>().ok()?,
            ))
        })();
        let (c1, p1, c2, p2) = parsed.ok_or_else(|| bad_line(line))?;
        binner.push(c1, p1.saturating_sub(1), c2, p2.saturating_sub(1), 1.0);
    }
    binner.finish()
}

/// HiC-Pro: `bin1 bin2 count` with 1-based bin numbers defined by a `chrom start end number` table.
fn hicpro(text: &str, bins_path: &str, query: &Query) -> Result<Coo> {
    let bed = super::inflate(Source::open(bins_path)?.all()?)?.into_owned();
    let mut position: HashMap<u64, (&str, u64)> = HashMap::new();
    let mut step = 0;
    let mut sizes: Vec<(&str, u64)> = Vec::new();
    for line in data_lines(std::str::from_utf8(&bed)?) {
        let f = fields(line);
        let parsed = (|| {
            Some((
                f.get(1)?.parse().ok()?,
                f.get(2)?.parse().ok()?,
                f.get(3)?.parse().ok()?,
            ))
        })();
        let (start, end, number): (u64, u64, u64) = parsed.ok_or_else(|| bad_line(line))?;
        step = step.max(end - start);
        position.insert(number, (f[0], start));
        match sizes.last_mut() {
            Some(last) if last.0 == f[0] => last.1 = end,
            _ => sizes.push((f[0], end)),
        }
    }
    let mut binner = Binner::new(step, query);
    for (chrom, size) in sizes {
        binner.size(chrom, size);
    }
    for line in data_lines(text) {
        let f = fields(line);
        let parsed = (|| {
            Some((
                position.get(&f.first()?.parse().ok()?)?,
                position.get(&f.get(1)?.parse().ok()?)?,
                f.get(2)?.parse().ok()?,
            ))
        })();
        let (a, b, v): (&(&str, u64), &(&str, u64), f64) = parsed.ok_or_else(|| bad_line(line))?;
        binner.push(a.0, a.1, b.0, b.1, v);
    }
    binner.finish()
}

/// Detect the flavour of a text file from its first data line and read it.
pub fn read(bytes: &[u8], query: &Query) -> Result<Coo> {
    let text = std::str::from_utf8(bytes)
        .map_err(|_| "not a recognised contact map format (neither .hic, HDF5, .npy nor text)")?;
    if let Some(bins) = &query.bins {
        return hicpro(text, bins, query);
    }
    let first = fields(data_lines(text).next().ok_or("empty file")?);
    let number = |i: usize| first.get(i).is_some_and(|t| t.parse::<f64>().is_ok());
    let looks_like_pairs = text.starts_with("## pairs")
        || (first.len() >= 5 && !number(1) && number(2) && !number(3) && number(4));
    let looks_like_bg2 = first.len() >= 7
        && !number(0)
        && number(1)
        && number(2)
        && !number(3)
        && number(4)
        && number(5)
        && number(6);
    match query.format.as_deref() {
        Some("pairs") => pairs(text, query),
        Some("bg2") => bg2(text, query),
        Some("matrix") => Ok(numeric(&tokenize(bytes))),
        Some(other) => Err(format!("unknown text format '{other}' (expected pairs, bg2 or matrix)").into()),
        None if looks_like_pairs => pairs(text, query),
        None if looks_like_bg2 => bg2(text, query),
        None if query.regions().is_some() || query.resolution.is_some() => Err("plain matrices carry no genomic coordinates: drop the region and resolution options, or name the format (pairs, bg2) if chromosome names are numbers".into()),
        None => Ok(numeric(&tokenize(bytes))),
    }
}
