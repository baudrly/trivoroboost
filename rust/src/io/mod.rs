//! Readers for Hi-C contact maps.
//!
//! | Format | Recognised by | Needs |
//! |---|---|---|
//! | Cooler `.cool`, multi-resolution `.mcool` | HDF5 signature | `resolution` for `.mcool` (or a `file::/resolutions/N` path) |
//! | Juicer `.hic` (versions 6 to 9), local or `http(s)://` | `HIC` signature | `resolution` |
//! | 4DN `.pairs` | `## pairs` header or pair columns | `resolution` |
//! | bedGraph2 `.bg2` | seven columns, two of them names | |
//! | HiC-Pro `.matrix` | `bins` (the `_abs.bed` file) | |
//! | Sparse `row col value [value2]`, with or without a `rows cols nnz` first line | numeric columns | |
//! | Dense text matrix | numeric columns | |
//! | NumPy `.npy` dense matrix | NPY signature | |
//!
//! Text formats may be gzip-compressed. Remote `.hic` files are read by HTTP range requests, so only
//! the blocks covering the requested region are transferred; other remote formats are fetched whole.

mod cool;
mod hic;
mod npy;
mod text;

use crate::Result;
use crate::contacts::{Axis, Coo};
use memmap2::Mmap;
use std::borrow::Cow;
use std::fs::File;
use std::io::Read;
use std::str::FromStr;
use std::sync::OnceLock;

/// A genomic interval, 0-based and half-open; `end` is `None` for "to the end of the chromosome".
#[derive(Clone, Debug, PartialEq)]
pub struct Region {
    pub chrom: String,
    pub start: u64,
    pub end: Option<u64>,
}

impl FromStr for Region {
    type Err = crate::Error;

    /// Parse `chr`, or `chr:start-end` (1-based inclusive start, thousands separators allowed).
    fn from_str(s: &str) -> Result<Self> {
        let whole = || Region {
            chrom: s.to_string(),
            start: 0,
            end: None,
        };
        let Some((chrom, range)) = s.rsplit_once(':') else {
            return Ok(whole());
        };
        let Some((a, b)) = range.split_once('-') else {
            return Ok(whole());
        };
        let number = |t: &str| t.replace([',', '_'], "").parse::<u64>();
        match (number(a), number(b)) {
            (Ok(start), Ok(end)) if end > start.saturating_sub(1) => Ok(Region {
                chrom: chrom.to_string(),
                start: start.saturating_sub(1),
                end: Some(end),
            }),
            _ => {
                Err(format!("cannot read region '{s}' (expected chrom or chrom:start-end)").into())
            }
        }
    }
}

/// What to extract from a file.
#[derive(Clone, Debug, Default)]
pub struct Query {
    /// Bin size in base pairs.
    pub resolution: Option<u64>,
    /// Rows of the matrix; `None` for the whole genome.
    pub region: Option<Region>,
    /// Columns of the matrix when they differ from the rows (a rectangular, non-symmetric extract).
    pub region2: Option<Region>,
    /// HiC-Pro bin table (`*_abs.bed`).
    pub bins: Option<String>,
    /// Force a text flavour (`pairs`, `bg2` or `matrix`) instead of detecting it; needed when
    /// chromosome names are numbers.
    pub format: Option<String>,
}

impl Query {
    pub(crate) fn resolution(&self) -> Result<u64> {
        self.resolution
            .filter(|&r| r > 0)
            .ok_or_else(|| "this format needs a resolution (bin size in base pairs)".into())
    }

    /// Row and column regions, and whether they are the same (a symmetric extract).
    pub(crate) fn regions(&self) -> Option<(&Region, &Region, bool)> {
        let r1 = self.region.as_ref()?;
        let r2 = self.region2.as_ref().unwrap_or(r1);
        Some((r1, r2, r1 == r2))
    }
}

/// The bins of one chromosome covered by a region: `[lo, hi)` in bins from the chromosome start.
pub(crate) fn bin_span(region: &Region, chrom_len: u64, step: u64) -> Result<(u64, u64, Axis)> {
    let end = region.end.unwrap_or(chrom_len).min(chrom_len);
    if region.start >= end {
        return Err(format!(
            "region {}:{}-{} is empty or beyond the chromosome end ({chrom_len})",
            region.chrom,
            region.start + 1,
            end
        )
        .into());
    }
    let lo = region.start / step;
    Ok((
        lo,
        end.div_ceil(step),
        Axis {
            chrom: region.chrom.clone(),
            start: lo * step,
            step,
        },
    ))
}

/// Chromosomes and resolutions available in a multi-chromosome file.
#[derive(Debug)]
pub struct Description {
    pub format: &'static str,
    pub resolutions: Vec<u64>,
    pub chroms: Vec<(String, u64)>,
}

pub(crate) fn is_url(path: &str) -> bool {
    path.starts_with("http://") || path.starts_with("https://")
}

/// Whether two chromosome names agree, ignoring a `chr` prefix (`chr2L` and `2L` are the same).
pub(crate) fn same_chrom(a: &str, b: &str) -> bool {
    a.strip_prefix("chr").unwrap_or(a) == b.strip_prefix("chr").unwrap_or(b)
}

/// Index of a region's chromosome in a file's chromosome list.
pub(crate) fn find_chrom(chroms: &[(String, u64)], region: &Region) -> Result<usize> {
    chroms
        .iter()
        .position(|(name, _)| same_chrom(name, &region.chrom))
        .ok_or_else(|| {
            let names: Vec<&str> = chroms.iter().map(|c| c.0.as_str()).collect();
            format!(
                "no chromosome '{}' (available: {})",
                region.chrom,
                names.join(", ")
            )
            .into()
        })
}

/// HTTP client trusting the operating system's certificate store, so that it also works behind
/// proxies that re-sign TLS.
fn agent() -> &'static ureq::Agent {
    static AGENT: OnceLock<ureq::Agent> = OnceLock::new();
    AGENT.get_or_init(|| {
        let tls = ureq::tls::TlsConfig::builder()
            .root_certs(ureq::tls::RootCerts::PlatformVerifier)
            .build();
        ureq::Agent::config_builder().tls_config(tls).build().into()
    })
}

/// `len` bytes at `offset` of a remote file.
pub(crate) fn fetch_range(url: &str, offset: u64, len: usize) -> Result<Vec<u8>> {
    let range = format!("bytes={offset}-{}", offset + len as u64 - 1);
    let mut response = agent()
        .get(url)
        .header("Range", &range)
        .call()
        .map_err(|e| format!("{url}: {e}"))?;
    if response.status().as_u16() != 206 {
        return Err(format!(
            "{url}: the server ignored the byte-range request (HTTP {})",
            response.status()
        )
        .into());
    }
    Ok(response
        .body_mut()
        .with_config()
        .limit(len as u64)
        .read_to_vec()?)
}

/// Random access to a local (memory-mapped) or remote file.
pub(crate) enum Source {
    Local(Mmap),
    Remote(String),
}

impl Source {
    pub fn open(path: &str) -> Result<Self> {
        if is_url(path) {
            return Ok(Source::Remote(path.to_string()));
        }
        let file = File::open(path).map_err(|e| format!("{path}: {e}"))?;
        // SAFETY: the map is read-only; the file is assumed not to be truncated while in use.
        Ok(Source::Local(
            unsafe { Mmap::map(&file) }.map_err(|e| format!("{path}: {e}"))?,
        ))
    }

    /// Up to `len` bytes at `offset` (fewer at the end of a local file).
    pub fn read(&self, offset: u64, len: usize) -> Result<Cow<'_, [u8]>> {
        match self {
            Source::Local(map) => {
                let start = (offset as usize).min(map.len());
                Ok(Cow::Borrowed(&map[start..(start + len).min(map.len())]))
            }
            Source::Remote(url) => fetch_range(url, offset, len).map(Cow::Owned),
        }
    }

    /// The whole file.
    pub fn all(&self) -> Result<Cow<'_, [u8]>> {
        match self {
            Source::Local(map) => Ok(Cow::Borrowed(&map[..])),
            Source::Remote(url) => {
                let mut response = agent().get(url).call().map_err(|e| format!("{url}: {e}"))?;
                Ok(Cow::Owned(
                    response
                        .body_mut()
                        .with_config()
                        .limit(u64::MAX)
                        .read_to_vec()?,
                ))
            }
        }
    }
}

const HDF5: &[u8] = b"\x89HDF\r\n\x1a\n";
const GZIP: &[u8] = &[0x1f, 0x8b];

/// Split `file.mcool::/resolutions/1000` into the file and the group inside it.
fn split_uri(path: &str) -> (&str, Option<&str>) {
    path.split_once("::")
        .map_or((path, None), |(file, group)| (file, Some(group)))
}

fn inflate(bytes: Cow<'_, [u8]>) -> Result<Cow<'_, [u8]>> {
    if !bytes.starts_with(GZIP) {
        return Ok(bytes);
    }
    let mut out = Vec::new();
    flate2::read::MultiGzDecoder::new(&bytes[..]).read_to_end(&mut out)?;
    Ok(Cow::Owned(out))
}

/// Read the part of a contact map selected by `query`. The format is detected from the content.
pub fn read(path: &str, query: &Query) -> Result<Coo> {
    let (file, group) = split_uri(path);
    let source = Source::open(file)?;
    let magic = source.read(0, 8)?;
    let result = if magic.starts_with(b"HIC") {
        hic::read(&source, query)
    } else if magic.starts_with(HDF5) {
        cool::read(file, group, query)
    } else {
        let bytes = inflate(source.all()?)?;
        if bytes.starts_with(npy::MAGIC) {
            npy::read(&bytes)
        } else {
            text::read(&bytes, query)
        }
    };
    result.map_err(|e| format!("{file}: {e}").into())
}

/// List the chromosomes and resolutions of a `.hic`, `.cool` or `.mcool` file.
pub fn describe(path: &str) -> Result<Description> {
    let (file, group) = split_uri(path);
    let source = Source::open(file)?;
    let magic = source.read(0, 8)?;
    if magic.starts_with(b"HIC") {
        hic::describe(&source)
    } else if magic.starts_with(HDF5) {
        cool::describe(file, group)
    } else {
        Err(format!("{file}: only .hic, .cool and .mcool files can be listed").into())
    }
}
