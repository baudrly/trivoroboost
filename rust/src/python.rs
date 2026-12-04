//! Python bindings (`trivoroboost._core`), built with the `python` feature.

use crate::agglomerate::Options;
use crate::contacts::{Contacts, Coo, Symmetry, build_contacts};
use crate::ensemble::{Geometry, Summary, voronoi_bin};
use crate::io::{self, Query};
use crate::output;
use numpy::{PyArray1, PyArray2, PyArrayMethods, PyReadonlyArray1};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use std::sync::Arc;

fn value_error(e: impl ToString) -> PyErr {
    PyValueError::new_err(e.to_string())
}

fn symmetry(name: &str) -> PyResult<Symmetry> {
    match name {
        "auto" => Ok(Symmetry::Auto),
        "yes" => Ok(Symmetry::Yes),
        "no" => Ok(Symmetry::No),
        other => Err(value_error(format!(
            "unknown symmetric value '{other}' (expected auto, yes or no)"
        ))),
    }
}

/// The non-empty pixels of one or more maps, sorted by (row, column).
#[pyclass(name = "Contacts", module = "trivoroboost", frozen)]
struct PyContacts(Arc<Contacts>);

#[pymethods]
impl PyContacts {
    /// Matrix shape (rows, columns).
    #[getter]
    fn shape(&self) -> (usize, usize) {
        (self.0.shape[0], self.0.shape[1])
    }

    /// Whether the points are the upper triangle of a symmetric map.
    #[getter]
    fn symmetric(&self) -> bool {
        self.0.symmetric
    }

    #[getter]
    fn row<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<u32>> {
        PyArray1::from_slice(py, &self.0.row)
    }

    #[getter]
    fn col<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<u32>> {
        PyArray1::from_slice(py, &self.0.col)
    }

    /// One array of counts per map.
    #[getter]
    fn counts<'py>(&self, py: Python<'py>) -> Vec<Bound<'py, PyArray1<f64>>> {
        self.0
            .counts
            .iter()
            .map(|c| PyArray1::from_slice(py, c))
            .collect()
    }

    /// Total contacts per map.
    #[getter]
    fn totals(&self) -> Vec<f64> {
        self.0.totals.clone()
    }

    /// `((chrom, start, bin size), (chrom, start, bin size))` for rows and columns, when known.
    #[getter]
    fn axes(&self) -> Option<Vec<(String, u64, u64)>> {
        self.0.axes.as_ref().map(|axes| {
            axes.iter()
                .map(|a| (a.chrom.clone(), a.start, a.step))
                .collect()
        })
    }

    fn __len__(&self) -> usize {
        self.0.row.len()
    }

    fn __repr__(&self) -> String {
        format!(
            "Contacts({} x {}, {} maps, {} non-empty pixels{})",
            self.0.shape[0],
            self.0.shape[1],
            self.0.counts.len(),
            self.0.row.len(),
            if self.0.symmetric { ", symmetric" } else { "" }
        )
    }
}

/// Ensemble means per non-empty pixel, plus the first partition.
#[pyclass(name = "Result", module = "trivoroboost", frozen)]
struct PyBinned {
    contacts: Arc<Contacts>,
    geometry: Geometry,
    summary: Summary,
}

#[pymethods]
impl PyBinned {
    #[getter]
    fn contacts(&self) -> PyContacts {
        PyContacts(self.contacts.clone())
    }

    /// Depth-normalised log2 ratio of the first map over the second.
    #[getter]
    fn log2_ratio<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        PyArray1::from_slice(py, &self.summary.log_ratio)
    }

    /// Standard deviation of the log2 ratio across realisations.
    #[getter]
    fn log2_ratio_sd<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        PyArray1::from_slice(py, &self.summary.sd)
    }

    /// Wald z-score of the ratio.
    #[getter]
    fn z<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        PyArray1::from_slice(py, &self.summary.z)
    }

    /// Contacts per pixel, one array per map.
    #[getter]
    fn density<'py>(&self, py: Python<'py>) -> Vec<Bound<'py, PyArray1<f64>>> {
        self.summary
            .density
            .iter()
            .map(|d| PyArray1::from_slice(py, d))
            .collect()
    }

    /// Mean bin area in pixels.
    #[getter]
    fn bin_area<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        PyArray1::from_slice(py, &self.summary.bin_area)
    }

    /// Bin of every pixel in the first realisation.
    #[getter]
    fn labels<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<u32>> {
        PyArray1::from_slice(py, &self.summary.bins.label)
    }

    /// Mean number of bins per realisation.
    #[getter]
    fn mean_bins(&self) -> f64 {
        self.summary.mean_bins
    }

    #[getter]
    fn runs(&self) -> u32 {
        self.summary.runs
    }

    /// Paint a per-pixel array (e.g. `log2_ratio`) onto the matrix: a 2-D float32 array in which
    /// empty pixels take the value of the Voronoi cell they fall in. Matrices with a side above
    /// 4096 are returned at reduced resolution.
    fn raster<'py>(
        &self,
        py: Python<'py>,
        values: PyReadonlyArray1<'py, f64>,
    ) -> PyResult<Bound<'py, PyArray2<f32>>> {
        let values = values.as_slice()?;
        if values.len() != self.contacts.row.len() {
            return Err(value_error(format!(
                "expected {} values, one per non-empty pixel, got {}",
                self.contacts.row.len(),
                values.len()
            )));
        }
        let image = py.detach(|| self.summary.raster(&self.geometry, values));
        PyArray1::from_vec(py, image).reshape(self.geometry.grid)
    }

    /// Write the per-pixel table as tab-separated text.
    fn write_tsv(&self, path: &str) -> PyResult<()> {
        let file = std::fs::File::create(path).map_err(value_error)?;
        output::write_tsv(
            &mut std::io::BufWriter::new(file),
            &self.contacts,
            &self.summary,
        )
        .map_err(value_error)
    }

    fn __repr__(&self) -> String {
        format!(
            "Result({} non-empty pixels, {:.0} bins on average over {} realisations)",
            self.contacts.row.len(),
            self.summary.mean_bins,
            self.summary.runs
        )
    }
}

/// Read one or more maps of the same region from files or URLs.
#[pyfunction]
#[pyo3(signature = (paths, resolution=None, region=None, region2=None, bins=None, format=None, symmetric="auto"))]
#[allow(clippy::too_many_arguments)]
fn load(
    py: Python<'_>,
    paths: Vec<String>,
    resolution: Option<u64>,
    region: Option<&str>,
    region2: Option<&str>,
    bins: Option<String>,
    format: Option<String>,
    symmetric: &str,
) -> PyResult<PyContacts> {
    let parse = |r: Option<&str>| r.map(str::parse).transpose().map_err(value_error);
    let query = Query {
        resolution,
        region: parse(region)?,
        region2: parse(region2)?,
        bins,
        format,
    };
    let symmetry = symmetry(symmetric)?;
    py.detach(|| {
        build_contacts(
            paths
                .iter()
                .map(|p| io::read(p, &query))
                .collect::<crate::Result<_>>()?,
            symmetry,
        )
    })
    .map(|c| PyContacts(Arc::new(c)))
    .map_err(value_error)
}

/// Build contacts from coordinate arrays and one count array per map.
#[pyfunction]
#[pyo3(signature = (row, col, counts, shape, symmetric="auto"))]
fn from_coo(
    row: PyReadonlyArray1<'_, u32>,
    col: PyReadonlyArray1<'_, u32>,
    counts: Vec<PyReadonlyArray1<'_, f64>>,
    shape: (usize, usize),
    symmetric: &str,
) -> PyResult<PyContacts> {
    let values = counts
        .iter()
        .map(|c| c.as_slice().map(<[f64]>::to_vec))
        .collect::<Result<Vec<_>, _>>()?;
    let coo = Coo {
        shape: [shape.0, shape.1],
        row: row.as_slice()?.to_vec(),
        col: col.as_slice()?.to_vec(),
        values,
        ..Coo::default()
    };
    if coo.values.iter().any(|v| v.len() != coo.row.len()) || coo.col.len() != coo.row.len() {
        return Err(value_error(
            "row, col and every count array must have the same length",
        ));
    }
    build_contacts(vec![coo], symmetry(symmetric)?)
        .map(|c| PyContacts(Arc::new(c)))
        .map_err(value_error)
}

/// (format, resolutions, [(chromosome, length)]).
type Listing = (String, Vec<u64>, Vec<(String, u64)>);

/// Chromosomes and resolutions of a .hic, .cool or .mcool file.
#[pyfunction]
fn describe(py: Python<'_>, path: &str) -> PyResult<Listing> {
    py.detach(|| io::describe(path))
        .map(|d| (d.format.to_string(), d.resolutions, d.chroms))
        .map_err(value_error)
}

/// Voronoi-bin contacts and average `runs` random partitions.
#[pyfunction]
#[pyo3(signature = (contacts, threshold=20.0, criterion="count", policy="random", runs=20, seed=0, threads=None))]
#[allow(clippy::too_many_arguments)]
fn bin(
    py: Python<'_>,
    contacts: &PyContacts,
    threshold: f64,
    criterion: &str,
    policy: &str,
    runs: u32,
    seed: u32,
    threads: Option<usize>,
) -> PyResult<PyBinned> {
    let options = Options {
        threshold,
        criterion: criterion.parse().map_err(value_error)?,
        policy: policy.parse().map_err(value_error)?,
    };
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads.unwrap_or(0))
        .build()
        .map_err(value_error)?;
    let contacts = contacts.0.clone();
    let (geometry, summary) =
        py.detach(|| pool.install(|| voronoi_bin(&contacts, &options, runs.max(1), seed)));
    Ok(PyBinned {
        contacts,
        geometry,
        summary,
    })
}

/// Run the command-line tool with the given arguments (without the program name).
#[pyfunction]
fn cli(py: Python<'_>, args: Vec<String>) -> PyResult<()> {
    py.detach(|| crate::cli::run(std::iter::once("trivoroboost".to_string()).chain(args)))
        .map_err(|e| match e.downcast_ref::<clap::Error>() {
            Some(usage) => usage.exit(),
            None => value_error(e),
        })
}

#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyContacts>()?;
    m.add_class::<PyBinned>()?;
    for f in [
        wrap_pyfunction!(load, m)?,
        wrap_pyfunction!(from_coo, m)?,
        wrap_pyfunction!(describe, m)?,
        wrap_pyfunction!(bin, m)?,
        wrap_pyfunction!(cli, m)?,
    ] {
        m.add_function(f)?;
    }
    Ok(())
}
