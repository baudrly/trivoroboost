//! The `trivoroboost` command.

use crate::agglomerate::{Criterion, Options, Policy};
use crate::contacts::{Symmetry, build_contacts};
use crate::ensemble::voronoi_bin;
use crate::io::{self, Query, Region};
use crate::{Result, output};
use clap::Parser;
use std::fs::File;
use std::io::BufWriter;
use std::time::Instant;

/// Voronoi-bin one Hi-C contact map, or a pair of maps jointly (log2 ratio A/B).
///
/// Reads .cool, .mcool, .hic (local or URL), .pairs, .bg2, HiC-Pro, sparse or dense text and .npy.
/// A single 4-column "row col valueA valueB" table is treated as a pair.
#[derive(Parser)]
#[command(version, max_term_width = 100)]
struct Args {
    /// One map, or two to compare
    #[arg(required = true, num_args = 1..=2)]
    maps: Vec<String>,
    /// Minimum contacts per bin and per map; with --criterion se, the largest tolerated standard
    /// error of the log2 value
    #[arg(short, long, default_value_t = 20.0)]
    threshold: f64,
    /// count | se
    #[arg(short, long, default_value = "count")]
    criterion: Criterion,
    /// random | distance | nearest | weakest
    #[arg(short, long, default_value = "random")]
    policy: Policy,
    /// Random realisations to average
    #[arg(short, long, default_value_t = 20)]
    runs: u32,
    /// Random seed
    #[arg(short, long, default_value_t = 0)]
    seed: u32,
    /// Worker threads [default: all cores]
    #[arg(short = 'j', long)]
    threads: Option<usize>,
    /// Output prefix
    #[arg(short, long, default_value = "trivoroboost")]
    out: String,
    /// Also write dense matrices (<prefix>.<map>.npy)
    #[arg(short, long)]
    dense: bool,
    /// Bin size in base pairs (.mcool, .hic, .pairs)
    #[arg(short = 'b', long)]
    resolution: Option<u64>,
    /// Region to extract, e.g. chr2L or chr2L:5,000,001-10,000,000 [default: whole genome]
    #[arg(short = 'g', long)]
    region: Option<Region>,
    /// Second region for a rectangular (e.g. inter-chromosomal) extract
    #[arg(long, requires = "region")]
    region2: Option<Region>,
    /// HiC-Pro bin table (*_abs.bed) for .matrix inputs
    #[arg(long)]
    bins: Option<String>,
    /// Force a text format: pairs | bg2 | matrix
    #[arg(long)]
    format: Option<String>,
    /// auto | yes | no
    #[arg(long, default_value = "auto")]
    symmetric: String,
    /// List the chromosomes and resolutions of the inputs and exit
    #[arg(short, long)]
    list: bool,
}

/// Run the command line; `args` includes the program name.
pub fn run<I: IntoIterator<Item = String>>(args: I) -> Result<()> {
    let a = Args::try_parse_from(args)?;
    if a.list {
        for map in &a.maps {
            let d = io::describe(map)?;
            println!(
                "{map}\t{}\nresolutions\t{}",
                d.format,
                d.resolutions
                    .iter()
                    .map(u64::to_string)
                    .collect::<Vec<_>>()
                    .join(",")
            );
            for (name, length) in d.chroms {
                println!("{name}\t{length}");
            }
        }
        return Ok(());
    }
    let symmetry = match a.symmetric.as_str() {
        "auto" => Symmetry::Auto,
        "yes" => Symmetry::Yes,
        "no" => Symmetry::No,
        other => {
            return Err(
                format!("unknown --symmetric value '{other}' (expected auto, yes or no)").into(),
            );
        }
    };
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(a.threads.unwrap_or(0))
        .build()?;
    pool.install(|| {
        let started = Instant::now();
        let query = Query { resolution: a.resolution, region: a.region.clone(), region2: a.region2.clone(), bins: a.bins.clone(), format: a.format.clone() };
        let tables = a.maps.iter().map(|m| io::read(m, &query)).collect::<Result<Vec<_>>>()?;
        let contacts = build_contacts(tables, symmetry)?;
        if contacts.row.is_empty() {
            return Err("no positive values were found in the requested region".into());
        }
        let options = Options { threshold: a.threshold, criterion: a.criterion, policy: a.policy };
        let (geometry, summary) = voronoi_bin(&contacts, &options, a.runs, a.seed);
        output::write_tsv(&mut BufWriter::new(File::create(format!("{}.bins.tsv", a.out))?), &contacts, &summary)?;
        if a.dense {
            for (name, values) in output::maps(&contacts, &summary) {
                output::write_npy(&mut BufWriter::new(File::create(format!("{}.{name}.npy", a.out))?), &summary.raster(&geometry, values), geometry.grid)?;
            }
        }
        println!(
            "{{\"shape\":[{},{}],\"symmetric\":{},\"points\":{},\"totals\":{:?},\"runs\":{},\"meanBins\":{},\"threads\":{},\"seconds\":{:.3}}}",
            contacts.shape[0],
            contacts.shape[1],
            contacts.symmetric,
            contacts.row.len(),
            contacts.totals,
            summary.runs,
            summary.mean_bins,
            rayon::current_num_threads(),
            started.elapsed().as_secs_f64()
        );
        Ok(())
    })
}
