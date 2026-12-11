//! `Expression` (gene expression data) and the results of GIMME and iMAT.

use std::path::PathBuf;

use fluxome::expression::Combine;
use fluxome::{Expression, Normalize};
use pyo3::exceptions::{PyKeyError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList, PyString};

use crate::OrRaise;
use crate::model::PyModel;
use crate::results::PySolution;

/// Gene expression values by gene id, for `Model.eflux`, `gimme` and
/// `imat`.
///
/// Build one from a dict, a pandas `Series` (anything with `.items()`) or
/// `(gene, value)` pairs, or read a two-column file with
/// `Expression.read(path)`. `None` and NaN values leave a gene without
/// data. Ids the model doesn't have are ignored.
#[pyclass(name = "Expression", module = "fluxome", frozen)]
#[derive(Clone)]
pub struct PyExpression {
    pub(crate) inner: Expression,
}

/// Gene values from a mapping (`.items()`) or an iterable of pairs.
fn pairs(obj: &Bound<'_, PyAny>) -> PyResult<Expression> {
    let items = if obj.hasattr("items")? { obj.call_method0("items")? } else { obj.clone() };
    let mut values = Vec::new();
    for item in items
        .try_iter()
        .map_err(|_| PyTypeError::new_err("expression is a dict or Series of gene id -> value, or (gene, value) pairs"))?
    {
        let (gene, value): (Bound<'_, PyAny>, Bound<'_, PyAny>) = item?.extract()?;
        let gene = match gene.cast::<PyString>() {
            Ok(s) => s.to_cow()?.into_owned(),
            Err(_) => gene.getattr("id").and_then(|i| i.extract()).map_err(|_| {
                PyTypeError::new_err(format!(
                    "gene ids are str, not {}",
                    gene.get_type().name().map(|n| n.to_string()).unwrap_or_default()
                ))
            })?,
        };
        if value.is_none() {
            continue;
        }
        let value: f64 = value.extract()?;
        if value.is_nan() {
            continue;
        }
        if value.is_infinite() {
            return Err(PyValueError::new_err(format!("gene {gene} has an infinite value")));
        }
        values.push((gene, value));
    }
    Ok(Expression::new(values))
}

/// An expression argument: an `Expression`, or anything `Expression()`
/// accepts.
pub(crate) fn expression_arg(obj: &Bound<'_, PyAny>) -> PyResult<Expression> {
    match obj.cast::<PyExpression>() {
        Ok(e) => Ok(e.get().inner.clone()),
        Err(_) => pairs(obj),
    }
}

fn sum(a: f64, b: f64) -> f64 {
    a + b
}

/// An `and_=` or `or_=` rule combinator: `"min"`, `"max"` or `"sum"`.
pub(crate) fn combine(name: &str, arg: &str) -> PyResult<Combine> {
    match name {
        "min" => Ok(f64::min),
        "max" => Ok(f64::max),
        "sum" => Ok(sum),
        _ => Err(PyValueError::new_err(format!("{arg}={name:?} is not \"min\", \"max\" or \"sum\""))),
    }
}

/// E-Flux's `normalize=`: `"max"`, a percentile such as `"p95"`, or a
/// number.
pub(crate) fn normalize_arg(obj: &Bound<'_, PyAny>) -> PyResult<Normalize> {
    if let Ok(s) = obj.cast::<PyString>() {
        let s = s.to_cow()?;
        if s == "max" {
            return Ok(Normalize::Max);
        }
        if let Some(p) = s.strip_prefix('p').and_then(|p| p.parse::<f64>().ok())
            && (0.0..=100.0).contains(&p)
        {
            return Ok(Normalize::Quantile(p / 100.0));
        }
        return Err(PyValueError::new_err(format!("normalize={s:?} is not \"max\", a percentile like \"p95\", or a number")));
    }
    obj.extract::<f64>()
        .map(Normalize::Value)
        .map_err(|_| PyTypeError::new_err("normalize is \"max\", a percentile like \"p95\", or a number"))
}

#[pymethods]
impl PyExpression {
    /// From a dict or pandas `Series` of gene id -> value, or `(gene,
    /// value)` pairs.
    #[new]
    #[pyo3(signature = (values = None))]
    fn new(values: Option<&Bound<'_, PyAny>>) -> PyResult<PyExpression> {
        Ok(PyExpression { inner: values.map(pairs).transpose()?.unwrap_or_default() })
    }

    /// Reads a two-column file, gene then value, separated by tabs, commas
    /// or spaces, with or without a header line. `#` starts a comment;
    /// `NA`, `NaN` or empty values leave the gene without data.
    #[staticmethod]
    fn read(py: Python<'_>, path: PathBuf) -> PyResult<PyExpression> {
        let inner = py.detach(|| Expression::read(&path)).or_raise()?;
        Ok(PyExpression { inner })
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }

    fn __getitem__(&self, gene: &str) -> PyResult<f64> {
        self.inner.get(gene).ok_or_else(|| PyKeyError::new_err(gene.to_string()))
    }

    #[pyo3(signature = (gene, default = None))]
    fn get(&self, gene: &str, default: Option<f64>) -> Option<f64> {
        self.inner.get(gene).or(default)
    }

    fn __contains__(&self, gene: &str) -> bool {
        self.inner.get(gene).is_some()
    }

    /// The gene ids, sorted.
    fn keys(&self) -> Vec<String> {
        self.items().into_iter().map(|(g, _)| g).collect()
    }

    fn values(&self) -> Vec<f64> {
        self.items().into_iter().map(|(_, v)| v).collect()
    }

    /// `(gene, value)` pairs, sorted by gene id.
    fn items(&self) -> Vec<(String, f64)> {
        let mut items: Vec<(String, f64)> = self.inner.iter().map(|(g, v)| (g.to_string(), v)).collect();
        items.sort_by(|a, b| a.0.cmp(&b.0));
        items
    }

    fn __iter__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        Ok(PyList::new(py, self.keys())?.try_iter()?.into_any())
    }

    fn to_dict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let d = PyDict::new(py);
        for (g, v) in self.items() {
            d.set_item(g, v)?;
        }
        Ok(d)
    }

    /// The values as a pandas `Series` indexed by gene id.
    fn to_pandas<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let pd = py.import("pandas")?;
        let kwargs = PyDict::new(py);
        kwargs.set_item("dtype", "float64")?;
        kwargs.set_item("name", "expression")?;
        pd.call_method("Series", (self.to_dict(py)?,), Some(&kwargs))
    }

    /// How the data matches a model's genes: `(matched, unknown, missing)`
    /// as a dict with those keys. `unknown` are ids the model doesn't
    /// have; `missing` the model's genes without a value.
    fn coverage<'py>(&self, py: Python<'py>, model: PyRef<'_, PyModel>) -> PyResult<Bound<'py, PyDict>> {
        let c = self.inner.coverage(&model.inner);
        let d = PyDict::new(py);
        d.set_item("matched", c.matched)?;
        d.set_item("unknown", c.unknown)?;
        d.set_item("missing", c.missing)?;
        Ok(d)
    }

    /// Each reaction's value through its gene rule, `{reaction id:
    /// value}`, combining genes with `and_` and `or_` (`"min"`, `"max"` or
    /// `"sum"`). Reactions without a rule or data are left out.
    #[pyo3(signature = (model, and_ = "min", or_ = "sum"))]
    fn reaction_values<'py>(
        &self,
        py: Python<'py>,
        model: PyRef<'_, PyModel>,
        and_: &str,
        or_: &str,
    ) -> PyResult<Bound<'py, PyDict>> {
        let m = &model.inner;
        let values = self.inner.reaction_values(m, combine(and_, "and_")?, combine(or_, "or_")?);
        let d = PyDict::new(py);
        for (r, v) in m.reactions().iter().zip(values) {
            if let Some(v) = v {
                d.set_item(&r.id, v)?;
            }
        }
        Ok(d)
    }

    fn __repr__(&self) -> String {
        format!("<Expression of {} genes>", self.inner.len())
    }
}

/// The result of `Model.gimme`: the `solution`, the `inconsistency` score,
/// the `threshold` used, and `used_below`, the reactions below the
/// threshold that carry flux (`{id: flux}`). `result["PGI"]` is a flux.
#[pyclass(name = "GimmeResult", module = "fluxome", frozen)]
pub struct PyGimme {
    pub(crate) solution: Py<PySolution>,
    pub(crate) inner: fluxome::GimmeResult,
}

#[pymethods]
impl PyGimme {
    #[getter]
    fn solution(&self, py: Python<'_>) -> Py<PySolution> {
        self.solution.clone_ref(py)
    }

    /// `sum (t - x_j) |v_j|` over the reactions below the threshold.
    #[getter]
    fn inconsistency(&self) -> f64 {
        self.inner.inconsistency
    }

    #[getter]
    fn threshold(&self) -> f64 {
        self.inner.threshold
    }

    /// `{reaction id: flux}` of the reactions below the threshold that
    /// carry flux.
    #[getter]
    fn used_below<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let d = PyDict::new(py);
        for (id, v) in &self.inner.used_below {
            d.set_item(id, v)?;
        }
        Ok(d)
    }

    #[getter]
    fn objective(&self) -> f64 {
        self.inner.solution.objective
    }

    fn __getitem__(&self, key: &Bound<'_, PyAny>) -> PyResult<f64> {
        self.solution.get().__getitem__(key)
    }

    fn __repr__(&self) -> String {
        format!(
            "<GimmeResult objective={:.6} inconsistency={:.6} threshold={:.6}>",
            self.inner.solution.objective, self.inner.inconsistency, self.inner.threshold
        )
    }
}

/// The result of `Model.imat`: the `solution`; the reactions called
/// `high` and `low`; of those, the `active` and `inactive` ones; the
/// `score` (how many calls the fluxes agree with) and the `thresholds`
/// used, `(low, high)`. `result["PGI"]` is a flux.
#[pyclass(name = "ImatResult", module = "fluxome", frozen)]
pub struct PyImat {
    pub(crate) solution: Py<PySolution>,
    pub(crate) inner: fluxome::ImatResult,
}

#[pymethods]
impl PyImat {
    #[getter]
    fn solution(&self, py: Python<'_>) -> Py<PySolution> {
        self.solution.clone_ref(py)
    }

    /// Highly expressed reactions, in model order.
    #[getter]
    fn high(&self) -> Vec<String> {
        self.inner.high.clone()
    }

    /// Lowly expressed reactions, in model order.
    #[getter]
    fn low(&self) -> Vec<String> {
        self.inner.low.clone()
    }

    /// The highly expressed reactions that carry flux.
    #[getter]
    fn active(&self) -> Vec<String> {
        self.inner.active.clone()
    }

    /// The lowly expressed reactions that carry none.
    #[getter]
    fn inactive(&self) -> Vec<String> {
        self.inner.inactive.clone()
    }

    /// `len(active) + len(inactive)`: what iMAT maximizes.
    #[getter]
    fn score(&self) -> usize {
        self.inner.score()
    }

    /// `(low, high)`.
    #[getter]
    fn thresholds(&self) -> (f64, f64) {
        self.inner.thresholds
    }

    fn __getitem__(&self, key: &Bound<'_, PyAny>) -> PyResult<f64> {
        self.solution.get().__getitem__(key)
    }

    fn __repr__(&self) -> String {
        format!(
            "<ImatResult score={} ({} of {} high active, {} of {} low inactive)>",
            self.inner.score(),
            self.inner.active.len(),
            self.inner.high.len(),
            self.inner.inactive.len(),
            self.inner.low.len()
        )
    }
}
