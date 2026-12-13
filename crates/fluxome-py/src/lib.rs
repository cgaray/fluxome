//! Python bindings for fluxome: the `fluxome._fluxome` extension module,
//! re-exported by the `fluxome` Python package (`python/fluxome`).
//!
//! Build with maturin (`maturin develop -m crates/fluxome-py/Cargo.toml`),
//! which enables the `python` feature. Without it this crate compiles to
//! nothing, so `cargo test --workspace` needs neither Python nor PyO3.
#![cfg(feature = "python")]

mod expression;
mod model;
mod results;

use std::path::PathBuf;

use fluxome::{Error, Solver, Status};
use pyo3::create_exception;
use pyo3::exceptions::{PyException, PyKeyError, PyOSError, PyPermissionError, PyUserWarning, PyValueError};
use pyo3::prelude::*;

use crate::expression::{PyExpression, PyGimme, PyImat};
use crate::model::{PyGene, PyMetabolite, PyModel, PyReaction, PyView};
use crate::results::{
    PyDeletion, PyDeletions, PyDfba, PyEnvelope, PyEnvelopePoint, PyExchange, PyFinding, PyFva, PyMedium, PyPhasePlane,
    PyPhasePoint, PyReport, PySamples, PySolution, PySummary,
};

create_exception!(fluxome, SolverError, PyException, "The solver couldn't give an optimum.");
create_exception!(
    fluxome,
    Infeasible,
    SolverError,
    "No flux distribution satisfies the bounds and constraints (e.g. after a lethal deletion)."
);
create_exception!(fluxome, Unbounded, SolverError, "The objective can grow without limit.");

/// The Python exception for a fluxome error: `KeyError` for unknown ids
/// (with the closest id), `Infeasible` and `Unbounded` (subclasses of
/// `SolverError`), `OSError` for files, `ValueError` for the rest.
pub(crate) fn to_py(e: Error) -> PyErr {
    let msg = e.to_string();
    match e {
        Error::NotFound { .. } => PyKeyError::new_err(msg),
        Error::NotOptimal(Status::Infeasible) => Infeasible::new_err(msg),
        Error::NotOptimal(Status::Unbounded) => Unbounded::new_err(msg),
        Error::NotOptimal(_) | Error::Solver(_) => SolverError::new_err(msg),
        Error::Io { path, source } => {
            let code = source.raw_os_error();
            let path = path.into_os_string();
            // Python maps the native Windows code to errno and the appropriate subclass.
            #[cfg(windows)]
            if let Some(winerror) = code {
                return PyOSError::new_err((0, source.to_string(), path, winerror));
            }
            let args = (code, source.to_string(), path);
            if code.is_none() && source.kind() == std::io::ErrorKind::PermissionDenied {
                PyPermissionError::new_err(args)
            } else {
                PyOSError::new_err(args)
            }
        }
        _ => PyValueError::new_err(msg),
    }
}

/// `result.or_raise()?`: a fluxome result as a Python one.
pub(crate) trait OrRaise<T> {
    fn or_raise(self) -> PyResult<T>;
}

impl<T> OrRaise<T> for Result<T, Error> {
    fn or_raise(self) -> PyResult<T> {
        self.map_err(to_py)
    }
}

/// A `solver=` argument: `None` for the default.
pub(crate) fn parse_solver(name: Option<&str>) -> PyResult<Option<Solver>> {
    match name {
        None => Ok(None),
        Some(name) => {
            let s: Solver = name.parse().or_raise()?;
            s.backend().or_raise()?;
            Ok(Some(s))
        }
    }
}

/// Reads a model by file extension: `.json` (COBRA JSON), `.xml` /
/// `.sbml` (SBML) or `.mat` (COBRA Toolbox). Problems found in an SBML or
/// MAT file are issued as `UserWarning`s.
#[pyfunction]
fn read(py: Python<'_>, path: PathBuf) -> PyResult<PyModel> {
    let (model, warnings) = py.detach(|| fluxome::io::read_with_warnings(&path)).or_raise()?;
    warn(py, warnings)?;
    Ok(PyModel::from(model))
}

fn warn(py: Python<'_>, warnings: Vec<String>) -> PyResult<()> {
    let category = py.get_type::<PyUserWarning>();
    for w in warnings {
        PyErr::warn(py, &category, &std::ffi::CString::new(w).unwrap_or_default(), 1)?;
    }
    Ok(())
}

/// The solvers this build includes, e.g. `["feasible"]`.
#[pyfunction]
fn solvers() -> Vec<&'static str> {
    Solver::available().map(Solver::name).collect()
}

/// The solver used when none is given (`"feasible"` unless changed).
#[pyfunction]
fn default_solver() -> &'static str {
    fluxome::solver::default_solver().name()
}

/// Makes `name` the solver used when none is given.
#[pyfunction]
fn set_default_solver(name: &str) -> PyResult<()> {
    let s: Solver = name.parse().or_raise()?;
    fluxome::solver::set_default_solver(s).or_raise()
}

/// SteadyCom: the growth rate and abundances of a community of models
/// that share their external compartment `e`. `members` maps names to
/// models (a dict, or `(name, model)` pairs). Returns a dict with `growth`
/// and `abundances` (name to fraction of the biomass).
#[pyfunction]
#[pyo3(signature = (members, *, solver = None))]
fn steadycom<'py>(
    py: Python<'py>,
    members: &Bound<'py, PyAny>,
    solver: Option<&str>,
) -> PyResult<Bound<'py, pyo3::types::PyDict>> {
    let solver = parse_solver(solver)?;
    let items = match members.cast::<pyo3::types::PyDict>() {
        Ok(d) => d.items().into_any(),
        Err(_) => members.clone(),
    };
    let mut names = Vec::new();
    let mut models = Vec::new();
    for item in items.try_iter()? {
        let (name, model): (String, PyRef<'_, PyModel>) = item?.extract()?;
        names.push(name);
        models.push(model.inner.clone());
    }
    let r = py
        .detach(|| {
            let community = fluxome::Community::new(names.iter().map(String::as_str).zip(models.iter().map(AsRef::as_ref)))?;
            let mut sc = community.steadycom();
            if let Some(s) = solver {
                sc = sc.solver(s);
            }
            sc.run()
        })
        .or_raise()?;
    let out = pyo3::types::PyDict::new(py);
    out.set_item("growth", r.growth)?;
    let ab = pyo3::types::PyDict::new(py);
    for (n, x) in r.abundances {
        ab.set_item(n, x)?;
    }
    out.set_item("abundances", ab)?;
    Ok(out)
}

#[pymodule]
fn _fluxome(m: &Bound<'_, PyModule>) -> PyResult<()> {
    let py = m.py();
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add_function(wrap_pyfunction!(read, m)?)?;
    m.add_function(wrap_pyfunction!(solvers, m)?)?;
    m.add_function(wrap_pyfunction!(default_solver, m)?)?;
    m.add_function(wrap_pyfunction!(set_default_solver, m)?)?;
    m.add_function(wrap_pyfunction!(steadycom, m)?)?;
    m.add("SolverError", py.get_type::<SolverError>())?;
    m.add("Infeasible", py.get_type::<Infeasible>())?;
    m.add("Unbounded", py.get_type::<Unbounded>())?;
    m.add_class::<PyModel>()?;
    m.add_class::<PyView>()?;
    m.add_class::<PyReaction>()?;
    m.add_class::<PyMetabolite>()?;
    m.add_class::<PyGene>()?;
    m.add_class::<PySolution>()?;
    m.add_class::<PyFva>()?;
    m.add_class::<PyDeletions>()?;
    m.add_class::<PyDeletion>()?;
    m.add_class::<PySamples>()?;
    m.add_class::<PyReport>()?;
    m.add_class::<PyFinding>()?;
    m.add_class::<PySummary>()?;
    m.add_class::<PyExchange>()?;
    m.add_class::<PyExpression>()?;
    m.add_class::<PyGimme>()?;
    m.add_class::<PyImat>()?;
    m.add_class::<PyEnvelope>()?;
    m.add_class::<PyEnvelopePoint>()?;
    m.add_class::<PyPhasePlane>()?;
    m.add_class::<PyPhasePoint>()?;
    m.add_class::<PyMedium>()?;
    m.add_class::<PyDfba>()?;
    Ok(())
}
