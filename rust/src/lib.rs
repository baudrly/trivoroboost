//! Trivoroboost: adaptive binning of contact maps on the Delaunay graph of their non-empty pixels.
//!
//! ```no_run
//! use trivoroboost::{Options, Symmetry, build_contacts, io, voronoi_bin};
//! let query = io::Query { resolution: Some(10_000), region: Some("chr2L:1-5000000".parse()?), ..Default::default() };
//! let maps = vec![io::read("a.mcool", &query)?, io::read("b.hic", &query)?];
//! let contacts = build_contacts(maps, Symmetry::Auto)?;
//! let (geometry, result) = voronoi_bin(&contacts, &Options::default(), 20, 0);
//! let image = result.raster(&geometry, &result.log_ratio);
//! # Ok::<(), trivoroboost::Error>(())
//! ```

pub mod agglomerate;
pub mod cli;
pub mod contacts;
pub mod ensemble;
pub mod graph;
pub mod io;
pub mod output;
#[cfg(feature = "python")]
mod python;
pub mod raster;
pub mod rng;

pub use agglomerate::{Bins, Criterion, Options, Policy, agglomerate};
pub use contacts::{Axis, Contacts, Coo, Symmetry, build_contacts, contacts_from_dense};
pub use ensemble::{Geometry, Summary, prepare, run_ensemble, voronoi_bin};

pub type Error = Box<dyn std::error::Error + Send + Sync>;
pub type Result<T> = std::result::Result<T, Error>;
