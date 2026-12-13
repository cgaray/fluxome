//! Results of the analyses. They need neither numpy nor pandas;
//! `to_numpy()` and `to_pandas()` import them when called.

use fluxome::{Ids, Model, Solution};
use numpy::{PyArray1, PyArrayMethods};
use pyo3::exceptions::{PyIndexError, PyKeyError, PyTypeError};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList, PyString, PyTuple};

use crate::OrRaise;

/// A reaction named by id or position.
fn reaction_index(ids: &Ids, key: &Bound<'_, PyAny>) -> PyResult<usize> {
    if let Ok(s) = key.cast::<PyString>() {
        return ids.require(&*s.to_cow()?).or_raise();
    }
    if let Ok(r) = key.getattr("id")
        && let Ok(s) = r.cast::<PyString>()
    {
        return ids.require(&*s.to_cow()?).or_raise();
    }
    if let Ok(i) = key.extract::<usize>() {
        return ids.require(i).or_raise();
    }
    Err(PyTypeError::new_err("index by reaction id (str), Reaction or position (int)"))
}

fn dict_of<'py>(py: Python<'py>, ids: &Ids, values: &[f64]) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    for (id, v) in ids.iter().zip(values) {
        d.set_item(id, v)?;
    }
    Ok(d)
}

fn ids_list(ids: &Ids) -> Vec<&str> {
    ids.iter().collect()
}

/// An optimal flux distribution: `sol.objective`, `sol["PGK"]` (a flux),
/// `sol.fluxes` (a dict), `sol.shadow_prices`. Iterating gives the
/// reaction ids, so `dict(sol)` is the fluxes too.
#[pyclass(name = "Solution", module = "fluxome", frozen)]
pub struct PySolution {
    pub(crate) inner: Solution,
    metabolites: Ids,
}

impl PySolution {
    pub(crate) fn new(inner: Solution, model: &Model) -> PySolution {
        PySolution { inner, metabolites: model.metabolite_ids().clone() }
    }
}

#[pymethods]
impl PySolution {
    /// The objective value.
    #[getter]
    fn objective(&self) -> f64 {
        self.inner.objective
    }

    /// `"optimal"`, or `"feasible"` for the best solution of a MILP stopped
    /// at its time limit. No solution raises `Infeasible` or `Unbounded`
    /// instead.
    #[getter]
    fn status(&self) -> &'static str {
        if self.inner.optimal { "optimal" } else { "feasible" }
    }

    /// `{reaction id: flux}`, in model order.
    #[getter]
    fn fluxes<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        dict_of(py, self.inner.reaction_ids(), &self.inner.fluxes)
    }

    /// `{metabolite id: shadow price}`: the change in the objective per
    /// unit of the metabolite supplied. `None` if the solver gave no duals.
    #[getter]
    fn shadow_prices<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyDict>>> {
        self.inner.shadow_prices().map(|p| dict_of(py, &self.metabolites, p)).transpose()
    }

    /// `{reaction id: reduced cost}`, or `None` if the solver gave none.
    #[getter]
    fn reduced_costs<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyDict>>> {
        let ids = self.inner.reaction_ids();
        let costs: Option<Vec<f64>> = (0..ids.len()).map(|j| self.inner.reduced_cost(j).ok()).collect();
        costs.map(|c| dict_of(py, ids, &c)).transpose()
    }

    /// `sum |v|` over all reactions (what pFBA minimizes).
    #[getter]
    fn total_flux(&self) -> f64 {
        self.inner.total_flux()
    }

    /// Simplex iterations used.
    #[getter]
    fn iterations(&self) -> u64 {
        self.inner.iterations
    }

    pub(crate) fn __getitem__(&self, key: &Bound<'_, PyAny>) -> PyResult<f64> {
        Ok(self.inner.fluxes[reaction_index(self.inner.reaction_ids(), key)?])
    }

    /// A reaction's flux, or `default` if the id is unknown.
    #[pyo3(signature = (id, default = None))]
    fn get(&self, py: Python<'_>, id: &str, default: Option<Py<PyAny>>) -> PyResult<Py<PyAny>> {
        match self.inner.reaction_ids().get(id) {
            Some(j) => Ok(self.inner.fluxes[j].into_pyobject(py)?.into_any().unbind()),
            None => Ok(default.unwrap_or_else(|| py.None())),
        }
    }

    fn __contains__(&self, id: &str) -> bool {
        self.inner.reaction_ids().get(id).is_some()
    }

    fn __len__(&self) -> usize {
        self.inner.fluxes.len()
    }

    fn __iter__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        Ok(PyList::new(py, ids_list(self.inner.reaction_ids()))?.try_iter()?.into_any())
    }

    fn keys(&self) -> Vec<&str> {
        ids_list(self.inner.reaction_ids())
    }

    fn values(&self) -> Vec<f64> {
        self.inner.fluxes.clone()
    }

    fn items(&self) -> Vec<(&str, f64)> {
        self.inner.iter().collect()
    }

    /// The fluxes as a pandas `Series` indexed by reaction id.
    fn to_pandas<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let pd = py.import("pandas")?;
        let kwargs = PyDict::new(py);
        kwargs.set_item("index", ids_list(self.inner.reaction_ids()))?;
        kwargs.set_item("name", "fluxes")?;
        pd.call_method("Series", (self.inner.fluxes.clone(),), Some(&kwargs))
    }

    fn __repr__(&self) -> String {
        format!("<Solution objective={:.6} ({} fluxes)>", self.inner.objective, self.inner.fluxes.len())
    }
}

/// Flux ranges: a mapping from reaction id to `(min, max)`; `optimum` is
/// the objective's optimum.
#[pyclass(name = "FvaResult", module = "fluxome", frozen)]
pub struct PyFva {
    pub(crate) inner: fluxome::FvaResult,
}

impl PyFva {
    fn range(&self, id: &str) -> PyResult<(f64, f64)> {
        self.inner.range(id).map_err(|e| PyKeyError::new_err(e.to_string()))
    }
}

#[pymethods]
impl PyFva {
    #[getter]
    fn optimum(&self) -> f64 {
        self.inner.optimum
    }

    fn __getitem__(&self, key: &Bound<'_, PyAny>) -> PyResult<(f64, f64)> {
        let id = match key.cast::<PyString>() {
            Ok(s) => s.to_cow()?.into_owned(),
            Err(_) => key.getattr("id")?.extract()?,
        };
        self.range(&id)
    }

    #[pyo3(signature = (id, default = None))]
    fn get(&self, py: Python<'_>, id: &str, default: Option<Py<PyAny>>) -> PyResult<Py<PyAny>> {
        match self.inner.range(id) {
            Ok(r) => Ok(r.into_pyobject(py)?.into_any().unbind()),
            Err(_) => Ok(default.unwrap_or_else(|| py.None())),
        }
    }

    fn __contains__(&self, id: &str) -> bool {
        self.inner.range(id).is_ok()
    }

    fn __len__(&self) -> usize {
        self.inner.reactions.len()
    }

    fn __iter__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        Ok(PyList::new(py, self.keys())?.try_iter()?.into_any())
    }

    fn keys(&self) -> Vec<&str> {
        self.inner.iter().map(|(id, _, _)| id).collect()
    }

    fn values(&self) -> Vec<(f64, f64)> {
        self.inner.ranges.clone()
    }

    fn items(&self) -> Vec<(&str, (f64, f64))> {
        self.inner.iter().map(|(id, lo, hi)| (id, (lo, hi))).collect()
    }

    /// `{reaction id: (min, max)}`.
    fn to_dict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let d = PyDict::new(py);
        for (id, lo, hi) in self.inner.iter() {
            d.set_item(id, (lo, hi))?;
        }
        Ok(d)
    }

    /// A pandas `DataFrame` with columns `minimum` and `maximum`, indexed
    /// by reaction id (as cobrapy's `flux_variability_analysis`).
    fn to_pandas<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let pd = py.import("pandas")?;
        let columns = PyDict::new(py);
        columns.set_item("minimum", self.inner.ranges.iter().map(|r| r.0).collect::<Vec<_>>())?;
        columns.set_item("maximum", self.inner.ranges.iter().map(|r| r.1).collect::<Vec<_>>())?;
        let kwargs = PyDict::new(py);
        kwargs.set_item("index", self.keys())?;
        pd.call_method("DataFrame", (columns,), Some(&kwargs))
    }

    fn __repr__(&self) -> String {
        format!("<FvaResult of {} reactions, optimum {:.6}>", self.inner.reactions.len(), self.inner.optimum)
    }
}

/// One deletion: the deleted `ids`, the `objective` afterwards (`None` if
/// infeasible) and its fraction of the wild type's, `relative`.
#[pyclass(name = "Deletion", module = "fluxome", frozen)]
pub struct PyDeletion {
    inner: fluxome::Deletion,
}

#[pymethods]
impl PyDeletion {
    /// The deleted gene or reaction ids.
    #[getter]
    fn ids<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyTuple>> {
        PyTuple::new(py, &self.inner.ids)
    }

    /// The ids joined by `+`: `"b3916+b1723"`.
    #[getter]
    fn id(&self) -> String {
        self.inner.to_string()
    }

    #[getter]
    fn objective(&self) -> Option<f64> {
        self.inner.objective
    }

    #[getter]
    fn relative(&self) -> Option<f64> {
        self.inner.relative
    }

    /// Whether the objective falls below `threshold` times the wild type's
    /// (or no flux is feasible).
    #[pyo3(signature = (threshold = 0.01))]
    fn is_lethal(&self, threshold: f64) -> bool {
        self.inner.is_lethal(threshold)
    }

    fn __repr__(&self) -> String {
        match self.inner.objective {
            Some(z) => format!("<Deletion {}: objective {z:.6}>", self.inner),
            None => format!("<Deletion {}: infeasible>", self.inner),
        }
    }
}

/// The outcome of a deletion scan: `wild_type` (the unperturbed optimum),
/// and one `Deletion` per deleted gene, reaction or pair, by id:
/// `result["b1779"]`, `result["b3916", "b1723"]`.
#[pyclass(name = "DeletionResult", module = "fluxome", frozen)]
pub struct PyDeletions {
    pub(crate) inner: fluxome::DeletionResult,
}

impl PyDeletions {
    fn wrap(d: &fluxome::Deletion) -> PyDeletion {
        PyDeletion { inner: d.clone() }
    }
}

#[pymethods]
impl PyDeletions {
    #[getter]
    fn wild_type(&self) -> f64 {
        self.inner.wild_type
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }

    fn __getitem__(&self, key: &Bound<'_, PyAny>) -> PyResult<PyDeletion> {
        let ids: Vec<String> = match key.cast::<PyString>() {
            Ok(s) => s.to_cow()?.split('+').map(str::to_string).collect(),
            Err(_) => key.extract()?,
        };
        self.inner
            .iter()
            .find(|d| d.ids.len() == ids.len() && ids.iter().all(|i| d.ids.contains(i)))
            .map(Self::wrap)
            .ok_or_else(|| PyKeyError::new_err(format!("no deletion of {}", ids.join("+"))))
    }

    fn __iter__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let all: Vec<PyDeletion> = self.inner.iter().map(Self::wrap).collect();
        Ok(PyList::new(py, all)?.try_iter()?.into_any())
    }

    /// The deletions that leave the objective below `threshold` times the
    /// wild type's, or make the problem infeasible.
    #[pyo3(signature = (threshold = 0.01))]
    fn lethal(&self, threshold: f64) -> Vec<PyDeletion> {
        self.inner.lethal(threshold).map(Self::wrap).collect()
    }

    /// `{id: objective}` (`None` if infeasible); pairs are `"a+b"`.
    fn to_dict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let d = PyDict::new(py);
        for x in self.inner.iter() {
            d.set_item(x.to_string(), x.objective)?;
        }
        Ok(d)
    }

    /// A pandas `DataFrame` indexed by id (`"a+b"` for pairs) with columns
    /// `ids` (tuples), `objective` (NaN if infeasible), `relative` and
    /// `status` (`"optimal"` or `"infeasible"`).
    fn to_pandas<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let pd = py.import("pandas")?;
        let d = &self.inner.deletions;
        let columns = PyDict::new(py);
        let ids: Vec<Bound<'py, PyTuple>> = d.iter().map(|x| PyTuple::new(py, &x.ids)).collect::<PyResult<_>>()?;
        columns.set_item("ids", ids)?;
        columns.set_item("objective", d.iter().map(|x| x.objective.unwrap_or(f64::NAN)).collect::<Vec<_>>())?;
        columns.set_item("relative", d.iter().map(|x| x.relative.unwrap_or(f64::NAN)).collect::<Vec<_>>())?;
        columns.set_item(
            "status",
            d.iter().map(|x| if x.objective.is_some() { "optimal" } else { "infeasible" }).collect::<Vec<_>>(),
        )?;
        let kwargs = PyDict::new(py);
        kwargs.set_item("index", d.iter().map(|x| x.to_string()).collect::<Vec<_>>())?;
        pd.call_method("DataFrame", (columns,), Some(&kwargs))
    }

    fn __repr__(&self) -> String {
        format!("<DeletionResult of {} deletions, wild type {:.6}>", self.inner.len(), self.inner.wild_type)
    }
}

/// Sampled flux distributions, a samples x reactions matrix:
/// `to_numpy()` (or `numpy.asarray(samples)`), `to_pandas()`, and per
/// reaction `samples["PGK"]`, `mean`, `std`, `quantile`.
#[pyclass(name = "Samples", module = "fluxome", frozen)]
pub struct PySamples {
    pub(crate) inner: fluxome::Samples,
}

#[pymethods]
impl PySamples {
    /// `(samples, reactions)`.
    #[getter]
    fn shape(&self) -> (usize, usize) {
        (self.inner.num_samples(), self.inner.num_reactions())
    }

    /// The reaction ids, the matrix's columns.
    #[getter]
    fn reaction_ids(&self) -> Vec<&str> {
        ids_list(self.inner.reaction_ids())
    }

    fn __len__(&self) -> usize {
        self.inner.num_samples()
    }

    /// One reaction's flux in every sample.
    fn __getitem__(&self, key: &Bound<'_, PyAny>) -> PyResult<Vec<f64>> {
        let j = reaction_index(self.inner.reaction_ids(), key)?;
        Ok(self.inner.column(j).or_raise()?.to_vec())
    }

    /// Mean, or NaN for an empty sample.
    fn mean(&self, reaction: &str) -> PyResult<f64> {
        self.inner.mean(reaction).or_raise()
    }

    /// Sample standard deviation, or NaN for fewer than two observations.
    fn std(&self, reaction: &str) -> PyResult<f64> {
        self.inner.std_dev(reaction).or_raise()
    }

    /// The `q` quantile, `q` in `[0, 1]`, interpolated as numpy does. Empty samples return NaN.
    fn quantile(&self, reaction: &str, q: f64) -> PyResult<f64> {
        self.inner.quantile(reaction, q).or_raise()
    }

    /// The samples as a 2-d numpy array (needs numpy).
    fn to_numpy<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        // an ImportError without numpy (the numpy crate would panic)
        py.import("numpy")?;
        let flat = PyArray1::from_vec(py, self.inner.as_slice().to_vec());
        Ok(flat.reshape([self.inner.num_samples(), self.inner.num_reactions()])?.into_any())
    }

    #[pyo3(signature = (dtype = None, copy = None))]
    fn __array__<'py>(
        &self,
        py: Python<'py>,
        dtype: Option<&Bound<'py, PyAny>>,
        copy: Option<bool>,
    ) -> PyResult<Bound<'py, PyAny>> {
        let _ = copy;
        let a = self.to_numpy(py)?;
        match dtype {
            Some(t) if !t.is_none() => a.call_method1("astype", (t,)),
            _ => Ok(a),
        }
    }

    /// The samples as a pandas `DataFrame`, one column per reaction (as
    /// cobrapy's `sample`).
    fn to_pandas<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let pd = py.import("pandas")?;
        let kwargs = PyDict::new(py);
        kwargs.set_item("columns", self.reaction_ids())?;
        pd.call_method("DataFrame", (self.to_numpy(py)?,), Some(&kwargs))
    }

    /// The samples as a list of lists (no numpy needed).
    fn tolist(&self) -> Vec<Vec<f64>> {
        self.inner.iter().map(<[f64]>::to_vec).collect()
    }

    fn __repr__(&self) -> String {
        format!("<Samples: {} samples of {} reactions>", self.inner.num_samples(), self.inner.num_reactions())
    }
}

/// One check of a `QualityReport`.
#[pyclass(name = "Finding", module = "fluxome", frozen)]
pub struct PyFinding {
    inner: fluxome::Finding,
}

#[pymethods]
impl PyFinding {
    /// Stable identifier, e.g. `"mass_balance"`.
    #[getter]
    fn id(&self) -> &str {
        self.inner.id
    }

    #[getter]
    fn title(&self) -> &str {
        self.inner.title
    }

    /// Fraction of what was checked that is fine, or `None` if unscored.
    #[getter]
    fn score(&self) -> Option<f64> {
        self.inner.score
    }

    /// `"pass"`, `"warn"`, `"fail"` or `"info"`.
    #[getter]
    fn verdict(&self) -> String {
        self.inner.verdict().to_string()
    }

    #[getter]
    fn summary(&self) -> &str {
        &self.inner.summary
    }

    /// The offending reactions or metabolites, with details.
    #[getter]
    fn items(&self) -> Vec<String> {
        self.inner.items.clone()
    }

    fn __repr__(&self) -> String {
        format!("<Finding {} {}: {}>", self.inner.id, self.inner.verdict(), self.inner.summary)
    }
}

/// The results of `Model.check()`: `report.score`, and findings by id:
/// `report["mass_balance"]`.
#[pyclass(name = "QualityReport", module = "fluxome", frozen)]
pub struct PyReport {
    pub(crate) inner: fluxome::QualityReport,
}

#[pymethods]
impl PyReport {
    /// The mean score of the scored checks, in `[0, 1]`.
    #[getter]
    fn score(&self) -> f64 {
        self.inner.score()
    }

    #[getter]
    fn findings(&self) -> Vec<PyFinding> {
        self.inner.iter().map(|f| PyFinding { inner: f.clone() }).collect()
    }

    fn __getitem__(&self, id: &str) -> PyResult<PyFinding> {
        let ids = self.inner.iter().map(|f| f.id).collect::<Vec<_>>().join(", ");
        self.inner
            .get(id)
            .map(|f| PyFinding { inner: f.clone() })
            .ok_or_else(|| PyKeyError::new_err(format!("no check {id:?} (checks: {ids})")))
    }

    fn __contains__(&self, id: &str) -> bool {
        self.inner.get(id).is_some()
    }

    fn __len__(&self) -> usize {
        self.inner.findings.len()
    }

    fn __iter__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        Ok(PyList::new(py, self.findings())?.try_iter()?.into_any())
    }

    fn __str__(&self) -> String {
        let mut out = format!("score {:.0}%\n", 100.0 * self.inner.score());
        let w = self.inner.iter().map(|f| f.title.len()).max().unwrap_or(0);
        for f in self.inner.iter() {
            out.push_str(&format!("  {:<4}  {:<w$}  {}\n", f.verdict(), f.title, f.summary));
        }
        out
    }

    fn __repr__(&self) -> String {
        format!("<QualityReport score={:.3} ({} checks)>", self.inner.score(), self.inner.findings.len())
    }
}

/// One uptake or secretion of a `Summary`.
#[pyclass(name = "Exchange", module = "fluxome", frozen)]
pub struct PyExchange {
    inner: fluxome::Exchange,
}

#[pymethods]
impl PyExchange {
    /// The boundary reaction's id.
    #[getter]
    fn reaction(&self) -> &str {
        &self.inner.reaction
    }

    /// The exchanged metabolite's id.
    #[getter]
    fn metabolite(&self) -> &str {
        &self.inner.metabolite
    }

    /// Rate of uptake or secretion, positive.
    #[getter]
    fn rate(&self) -> f64 {
        self.inner.rate
    }

    /// Carbon atoms per molecule, if the formula is known.
    #[getter]
    fn carbons(&self) -> Option<f64> {
        self.inner.carbons
    }

    /// Share of all carbon taken up (or secreted), in `[0, 1]`.
    #[getter]
    fn carbon_share(&self) -> Option<f64> {
        self.inner.carbon_share
    }

    fn __repr__(&self) -> String {
        format!("<Exchange {} {:.4} ({})>", self.inner.metabolite, self.inner.rate, self.inner.reaction)
    }
}

/// What a flux distribution takes up and secretes; `print(summary)` shows a
/// table.
#[pyclass(name = "Summary", module = "fluxome", frozen)]
pub struct PySummary {
    pub(crate) inner: fluxome::FluxSummary,
}

#[pymethods]
impl PySummary {
    #[getter]
    fn objective(&self) -> f64 {
        self.inner.objective
    }

    /// Uptakes, largest rate first.
    #[getter]
    fn uptake(&self) -> Vec<PyExchange> {
        self.inner.uptake.iter().map(|e| PyExchange { inner: e.clone() }).collect()
    }

    /// Secretions, largest rate first.
    #[getter]
    fn secretion(&self) -> Vec<PyExchange> {
        self.inner.secretion.iter().map(|e| PyExchange { inner: e.clone() }).collect()
    }

    fn __str__(&self) -> String {
        self.inner.to_string()
    }

    fn __repr__(&self) -> String {
        format!(
            "<Summary objective={:.6}: {} uptakes, {} secretions>",
            self.inner.objective,
            self.inner.uptake.len(),
            self.inner.secretion.len()
        )
    }
}

fn nan(x: Option<f64>) -> f64 {
    x.unwrap_or(f64::NAN)
}

/// `k`, or `k + n` for negative `k`, if in range.
fn position(k: isize, n: usize, what: &str) -> PyResult<usize> {
    let n = n as isize;
    let j = if k < 0 { k + n } else { k };
    if !(0..n).contains(&j) {
        return Err(PyIndexError::new_err(format!("{what} {k} out of range ({n} {what}s)")));
    }
    Ok(j as usize)
}

/// One grid point of a production envelope: the fixed `x` fluxes (one per
/// axis), the target's `min` and `max` (`None` if infeasible), and its
/// carbon yields.
#[pyclass(name = "EnvelopePoint", module = "fluxome", frozen)]
pub struct PyEnvelopePoint {
    inner: fluxome::EnvelopePoint,
}

#[pymethods]
impl PyEnvelopePoint {
    /// The x fluxes, one per axis.
    #[getter]
    fn x<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyTuple>> {
        PyTuple::new(py, &self.inner.x)
    }

    #[getter]
    fn min(&self) -> Option<f64> {
        self.inner.min
    }

    #[getter]
    fn max(&self) -> Option<f64> {
        self.inner.max
    }

    /// Carbon atoms in the target per carbon atom taken up, at the
    /// minimum; `None` without carbon sources or formulas.
    #[getter]
    fn carbon_yield_min(&self) -> Option<f64> {
        self.inner.carbon_yield_min
    }

    #[getter]
    fn carbon_yield_max(&self) -> Option<f64> {
        self.inner.carbon_yield_max
    }

    fn __repr__(&self) -> String {
        let f = |v: Option<f64>| v.map_or("None".into(), |v| format!("{v:.6}"));
        format!("<EnvelopePoint x={:?} min={} max={}>", self.inner.x, f(self.inner.min), f(self.inner.max))
    }
}

/// A production envelope: one `EnvelopePoint` per grid point, in grid
/// order (`for p in env`, `env[0]`), and `to_pandas()` for a table.
#[pyclass(name = "EnvelopeResult", module = "fluxome", frozen)]
pub struct PyEnvelope {
    pub(crate) inner: fluxome::EnvelopeResult,
}

impl PyEnvelope {
    fn point(&self, k: usize) -> PyEnvelopePoint {
        PyEnvelopePoint { inner: self.inner.points[k].clone() }
    }
}

#[pymethods]
impl PyEnvelope {
    /// The target reaction's id.
    #[getter]
    fn target(&self) -> &str {
        self.inner.target_id()
    }

    /// The x axis reactions' ids.
    #[getter]
    fn x(&self) -> Vec<&str> {
        self.inner.x_ids()
    }

    /// The uptakes the carbon yields count.
    #[getter]
    fn carbon_sources(&self) -> Vec<&str> {
        self.inner.carbon_source_ids()
    }

    /// The distinct values of one x axis, in increasing order.
    fn axis(&self, reaction: &str) -> PyResult<Vec<f64>> {
        Ok(self.inner.axis(reaction).or_raise()?.to_vec())
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }

    fn __getitem__(&self, k: isize) -> PyResult<PyEnvelopePoint> {
        Ok(self.point(position(k, self.inner.len(), "point")?))
    }

    fn __iter__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let all: Vec<PyEnvelopePoint> = (0..self.inner.len()).map(|k| self.point(k)).collect();
        Ok(PyList::new(py, all)?.try_iter()?.into_any())
    }

    /// A pandas `DataFrame`, one row per grid point: a column per x axis
    /// (named by reaction id), then `min`, `max`, `carbon_yield_min` and
    /// `carbon_yield_max` (NaN where undefined).
    fn to_pandas<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let pd = py.import("pandas")?;
        let p = &self.inner.points;
        let columns = PyDict::new(py);
        for (k, id) in self.inner.x_ids().into_iter().enumerate() {
            columns.set_item(id, p.iter().map(|q| q.x[k]).collect::<Vec<_>>())?;
        }
        columns.set_item("min", p.iter().map(|q| nan(q.min)).collect::<Vec<_>>())?;
        columns.set_item("max", p.iter().map(|q| nan(q.max)).collect::<Vec<_>>())?;
        columns.set_item("carbon_yield_min", p.iter().map(|q| nan(q.carbon_yield_min)).collect::<Vec<_>>())?;
        columns.set_item("carbon_yield_max", p.iter().map(|q| nan(q.carbon_yield_max)).collect::<Vec<_>>())?;
        pd.call_method1("DataFrame", (columns,))
    }

    fn __repr__(&self) -> String {
        format!(
            "<EnvelopeResult of {} against {}: {} points>",
            self.inner.target_id(),
            self.inner.x_ids().join(", "),
            self.inner.len()
        )
    }
}

/// One grid point of a phase plane: the axis fluxes `x`, the `objective`
/// (`None` if infeasible), the `slopes` of the optimum along each axis,
/// and the `shadow_prices` (`{metabolite id: price}`, empty if
/// infeasible).
#[pyclass(name = "PhasePoint", module = "fluxome", frozen)]
pub struct PyPhasePoint {
    inner: fluxome::PhasePoint,
    metabolites: Ids,
}

#[pymethods]
impl PyPhasePoint {
    #[getter]
    fn x(&self) -> (f64, f64) {
        (self.inner.x[0], self.inner.x[1])
    }

    #[getter]
    fn objective(&self) -> Option<f64> {
        self.inner.objective
    }

    /// The change of the optimum per unit flux along each axis (NaN if
    /// infeasible).
    #[getter]
    fn slopes(&self) -> (f64, f64) {
        (self.inner.slopes[0], self.inner.slopes[1])
    }

    #[getter]
    fn shadow_prices<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        dict_of(py, &self.metabolites, &self.inner.shadow_prices)
    }

    fn __repr__(&self) -> String {
        let z = self.inner.objective.map_or("None".into(), |v| format!("{v:.6}"));
        format!("<PhasePoint x=({}, {}) objective={z}>", self.inner.x[0], self.inner.x[1])
    }
}

/// A phenotype phase plane: `points²` `PhasePoint`s, the second axis
/// varying fastest. `to_numpy()` is the objective as a 2-D grid (rows:
/// the first axis), `to_pandas()` a long table.
#[pyclass(name = "PhasePlaneResult", module = "fluxome", frozen)]
pub struct PyPhasePlane {
    pub(crate) inner: fluxome::PhasePlaneResult,
    pub(crate) metabolites: Ids,
}

impl PyPhasePlane {
    fn point(&self, k: usize) -> PyPhasePoint {
        PyPhasePoint { inner: self.inner.points[k].clone(), metabolites: self.metabolites.clone() }
    }
}

#[pymethods]
impl PyPhasePlane {
    /// The two axis reactions' ids.
    #[getter]
    fn x(&self) -> (&str, &str) {
        let [a, b] = self.inner.x_ids();
        (a, b)
    }

    /// The values of axis 0 or 1.
    fn axis(&self, k: usize) -> PyResult<Vec<f64>> {
        if k > 1 {
            return Err(PyIndexError::new_err("a phase plane has axes 0 and 1"));
        }
        Ok(self.inner.axis(k).to_vec())
    }

    /// The point at the `i`-th value of the first axis and the `j`-th of
    /// the second.
    fn at(&self, i: usize, j: usize) -> PyResult<PyPhasePoint> {
        let (n, m) = (self.inner.axis(0).len(), self.inner.axis(1).len());
        if i >= n || j >= m {
            return Err(PyIndexError::new_err(format!("({i}, {j}) is outside the {n} x {m} grid")));
        }
        Ok(self.point(i * m + j))
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }

    fn __getitem__(&self, k: isize) -> PyResult<PyPhasePoint> {
        Ok(self.point(position(k, self.inner.len(), "point")?))
    }

    fn __iter__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let all: Vec<PyPhasePoint> = (0..self.inner.len()).map(|k| self.point(k)).collect();
        Ok(PyList::new(py, all)?.try_iter()?.into_any())
    }

    /// The objective as a 2-D numpy array, `[i, j]` at the `i`-th value of
    /// the first axis and the `j`-th of the second; NaN where infeasible.
    fn to_numpy<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        py.import("numpy")?;
        let z: Vec<f64> = self.inner.iter().map(|p| nan(p.objective)).collect();
        let shape = [self.inner.axis(0).len(), self.inner.axis(1).len()];
        Ok(PyArray1::from_vec(py, z).reshape(shape)?.into_any())
    }

    #[pyo3(signature = (dtype = None, copy = None))]
    fn __array__<'py>(
        &self,
        py: Python<'py>,
        dtype: Option<&Bound<'py, PyAny>>,
        copy: Option<bool>,
    ) -> PyResult<Bound<'py, PyAny>> {
        let _ = copy;
        let a = self.to_numpy(py)?;
        match dtype {
            Some(t) if !t.is_none() => a.call_method1("astype", (t,)),
            _ => Ok(a),
        }
    }

    /// A pandas `DataFrame`, one row per point: the two axis fluxes (named
    /// by reaction id), `objective` (NaN if infeasible), `slope_x` and
    /// `slope_y`.
    fn to_pandas<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let pd = py.import("pandas")?;
        let p = &self.inner.points;
        let [a, b] = self.inner.x_ids();
        let columns = PyDict::new(py);
        columns.set_item(a, p.iter().map(|q| q.x[0]).collect::<Vec<_>>())?;
        columns.set_item(b, p.iter().map(|q| q.x[1]).collect::<Vec<_>>())?;
        columns.set_item("objective", p.iter().map(|q| nan(q.objective)).collect::<Vec<_>>())?;
        columns.set_item("slope_x", p.iter().map(|q| q.slopes[0]).collect::<Vec<_>>())?;
        columns.set_item("slope_y", p.iter().map(|q| q.slopes[1]).collect::<Vec<_>>())?;
        pd.call_method1("DataFrame", (columns,))
    }

    fn __repr__(&self) -> String {
        let [a, b] = self.inner.x_ids();
        format!("<PhasePlaneResult of {a} and {b}: {} points>", self.inner.len())
    }
}

/// A growth medium: a mapping from exchange id to import flux (positive),
/// in model order. `medium["EX_glc__D_e"]`; an exchange outside the
/// medium gives 0, an unknown id raises `KeyError`. `total` is the sum.
#[pyclass(name = "Medium", module = "fluxome", frozen)]
pub struct PyMedium {
    pub(crate) inner: fluxome::Medium,
}

#[pymethods]
impl PyMedium {
    /// The total import flux.
    #[getter]
    fn total(&self) -> f64 {
        self.inner.total()
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }

    fn __getitem__(&self, reaction: &Bound<'_, PyAny>) -> PyResult<f64> {
        let id: String = match reaction.cast::<PyString>() {
            Ok(s) => s.to_cow()?.into_owned(),
            Err(_) => reaction.getattr("id")?.extract()?,
        };
        self.inner.uptake(id.as_str()).or_raise()
    }

    #[pyo3(signature = (id, default = None))]
    fn get(&self, py: Python<'_>, id: &str, default: Option<Py<PyAny>>) -> PyResult<Py<PyAny>> {
        match self.inner.iter().find(|(r, _)| *r == id) {
            Some((_, v)) => Ok(v.into_pyobject(py)?.into_any().unbind()),
            None => Ok(default.unwrap_or_else(|| py.None())),
        }
    }

    fn __contains__(&self, id: &str) -> bool {
        self.inner.contains(id)
    }

    fn __iter__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        Ok(PyList::new(py, self.inner.ids())?.try_iter()?.into_any())
    }

    fn keys(&self) -> Vec<&str> {
        self.inner.ids()
    }

    fn values(&self) -> Vec<f64> {
        self.inner.iter().map(|(_, v)| v).collect()
    }

    fn items(&self) -> Vec<(&str, f64)> {
        self.inner.iter().collect()
    }

    fn to_dict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let d = PyDict::new(py);
        for (id, v) in self.inner.iter() {
            d.set_item(id, v)?;
        }
        Ok(d)
    }

    /// The medium as a pandas `Series` of import fluxes, indexed by
    /// exchange id (as cobrapy's `minimal_medium`).
    fn to_pandas<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let pd = py.import("pandas")?;
        let kwargs = PyDict::new(py);
        kwargs.set_item("index", self.keys())?;
        kwargs.set_item("name", "uptake")?;
        kwargs.set_item("dtype", "float64")?;
        pd.call_method("Series", (self.values(),), Some(&kwargs))
    }

    fn __repr__(&self) -> String {
        format!("<Medium of {} components, total uptake {:.6}>", self.inner.len(), self.inner.total())
    }
}

/// A dynamic FBA trajectory: `times`, `biomass` (gDW/L), `growth` (1/h
/// during the step from each time; NaN at the end), and `concentrations`,
/// `{exchange id: [mmol/L, ...]}`. `to_pandas()` gives one row per time.
#[pyclass(name = "DfbaResult", module = "fluxome", frozen)]
pub struct PyDfba {
    pub(crate) inner: fluxome::analysis::dfba::DfbaRun,
}

#[pymethods]
impl PyDfba {
    /// The tracked exchange reactions.
    #[getter]
    fn exchanges(&self) -> Vec<&str> {
        self.inner.exchanges.iter().map(String::as_str).collect()
    }

    /// Hours since the start.
    #[getter]
    fn times(&self) -> Vec<f64> {
        self.inner.points.iter().map(|p| p.time).collect()
    }

    #[getter]
    fn biomass(&self) -> Vec<f64> {
        self.inner.points.iter().map(|p| p.biomass).collect()
    }

    #[getter]
    fn growth(&self) -> Vec<f64> {
        self.inner.points.iter().map(|p| p.growth).collect()
    }

    /// `{exchange id: concentration at each time}`.
    #[getter]
    fn concentrations<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let d = PyDict::new(py);
        for (k, id) in self.inner.exchanges.iter().enumerate() {
            d.set_item(id, self.inner.points.iter().map(|p| p.concentrations[k]).collect::<Vec<_>>())?;
        }
        Ok(d)
    }

    fn __len__(&self) -> usize {
        self.inner.points.len()
    }

    /// A pandas `DataFrame` indexed by `time`, with columns `biomass`,
    /// `growth` and one per tracked exchange.
    fn to_pandas<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let pd = py.import("pandas")?;
        let columns = PyDict::new(py);
        columns.set_item("biomass", self.biomass())?;
        columns.set_item("growth", self.growth())?;
        for (id, c) in self.concentrations(py)?.iter() {
            columns.set_item(id, c)?;
        }
        let index_kwargs = PyDict::new(py);
        index_kwargs.set_item("name", "time")?;
        let kwargs = PyDict::new(py);
        kwargs.set_item("index", pd.call_method("Index", (self.times(),), Some(&index_kwargs))?)?;
        pd.call_method("DataFrame", (columns,), Some(&kwargs))
    }

    fn __repr__(&self) -> String {
        let last = self.inner.last();
        format!("<DfbaResult: {} points to {:.3} h, biomass {:.6} gDW/L>", self.inner.points.len(), last.time, last.biomass)
    }
}
