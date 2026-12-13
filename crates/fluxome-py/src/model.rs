//! `Model`, its `reactions` / `metabolites` / `genes` views, and the
//! `Reaction`, `Metabolite` and `Gene` handles, which read and write the
//! model they came from.

use std::collections::BTreeMap;
use std::collections::hash_map::DefaultHasher;
use std::hash::{Hash, Hasher};
use std::path::PathBuf;
use std::sync::{Arc, Mutex, TryLockError};

use fluxome::{Annotation, Error, FluxProblem, Model, Note, Notes, Solution, Solver};
use pyo3::exceptions::{PyIndexError, PyRuntimeError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyBool, PyDict, PyString, PyTuple};

use crate::expression::{PyGimme, PyImat, combine, expression_arg, normalize_arg};
use crate::results::{
    PyDeletions, PyDfba, PyEnvelope, PyFva, PyMedium, PyPhasePlane, PyReport, PySamples, PySolution, PySummary,
};
use crate::{OrRaise, parse_solver};

/// A metabolic model: metabolites, reactions with flux bounds, genes and
/// gene-reaction rules, and an objective.
///
/// Read one with `fluxome.read(path)`, or build one with
/// `Model("toy")` and `add_reaction`. Analyses are methods: `fba`, `pfba`,
/// `fva`, `deletions`, `sample`, `moma`, `room`, `check`, `eflux`, `gimme`,
/// `imat`, `envelope`, `phase_plane`, `minimal_medium`, `gapfill`, `dfba`.
///
/// `with model:` undoes every change made to the model inside the block.
#[pyclass(name = "Model", module = "fluxome")]
pub struct PyModel {
    // Copies and context snapshots share data until the first edit.
    pub(crate) inner: Arc<Model>,
    saved: Vec<Arc<Model>>,
    /// The LP of the last `fba()`, keyed by a hash of everything but the
    /// bounds and the objective, so repeated solves after bound or
    /// objective changes warm-start (as cobrapy's `optimize` does).
    lp: Mutex<Option<(u64, FluxProblem)>>,
}

impl From<Model> for PyModel {
    fn from(inner: Model) -> PyModel {
        Self::shared(Arc::new(inner))
    }
}

impl PyModel {
    fn shared(inner: Arc<Model>) -> Self {
        Self { inner, saved: Vec::new(), lp: Mutex::new(None) }
    }

    fn edit(&mut self) -> &mut Model {
        Arc::make_mut(&mut self.inner)
    }
}

/// A hash of the LP's structure: ids, stoichiometry, constraints and the
/// solver that will be used; not bounds or objective, which a cached problem
/// updates. The ids matter because a solution names its fluxes by them.
fn structure_key(m: &Model, solver: Option<Solver>) -> u64 {
    let mut h = DefaultHasher::new();
    solver.unwrap_or_else(fluxome::solver::default_solver).hash(&mut h);
    (m.num_reactions(), m.num_metabolites(), m.constraints().len()).hash(&mut h);
    m.reaction_ids().iter().for_each(|id| id.hash(&mut h));
    m.metabolite_ids().iter().for_each(|id| id.hash(&mut h));
    m.constraint_ids().iter().for_each(|id| id.hash(&mut h));
    for r in m.reactions() {
        for &(i, c) in &r.metabolites {
            (i, c.to_bits()).hash(&mut h);
        }
        usize::MAX.hash(&mut h);
    }
    for c in m.constraints() {
        for &(j, a) in &c.reactions {
            (j, a.to_bits()).hash(&mut h);
        }
        (c.lower_bound.to_bits(), c.upper_bound.to_bits()).hash(&mut h);
    }
    h.finish()
}

/// Brings a cached problem's bounds and objective up to date with `m`.
fn sync(p: &mut FluxProblem, m: &Model) -> Result<(), Error> {
    for (j, r) in m.reactions().iter().enumerate() {
        if p.bounds(j)? != (r.lower_bound, r.upper_bound) {
            p.set_bounds(j, (r.lower_bound, r.upper_bound))?;
        }
    }
    let objective: Vec<(usize, f64)> = m
        .reactions()
        .iter()
        .enumerate()
        .filter(|(_, r)| r.objective_coefficient != 0.0)
        .map(|(j, r)| (j, r.objective_coefficient))
        .collect();
    if p.objective() != objective || p.maximizing() != m.maximize {
        p.set_column_objective(&objective, m.maximize);
    }
    Ok(())
}

/// `lower <= upper`, neither NaN, as fluxome requires.
fn check_bounds(id: &str, lower: f64, upper: f64) -> PyResult<()> {
    if lower.is_nan() || upper.is_nan() || lower > upper || lower == f64::INFINITY || upper == f64::NEG_INFINITY {
        return Err(PyValueError::new_err(format!("reaction {id:?} can't have bounds ({lower}, {upper})")));
    }
    Ok(())
}

/// The error for a change while another thread is using the model; a
/// running analysis releases the GIL but keeps the model borrowed.
fn busy(_: impl std::fmt::Debug) -> PyErr {
    PyRuntimeError::new_err("the model is in use by another thread (e.g. a running analysis); change it after that finishes")
}

fn finite(id: &str, c: f64) -> PyResult<()> {
    if !c.is_finite() {
        return Err(PyValueError::new_err(format!("reaction {id:?} can't have objective coefficient {c}")));
    }
    Ok(())
}

/// An annotation or note value as cobrapy has it: a str, or a list of str.
#[derive(FromPyObject, IntoPyObject)]
enum Text {
    One(String),
    Many(Vec<String>),
}

/// An annotation as cobrapy shows it: lists, except a single SBO term.
fn annotation_out(a: &Annotation) -> BTreeMap<String, Text> {
    a.iter()
        .map(|(k, v)| {
            let t = match v.as_slice() {
                [one] if k == "sbo" => Text::One(one.clone()),
                _ => Text::Many(v.clone()),
            };
            (k.clone(), t)
        })
        .collect()
}

fn annotation_in(a: BTreeMap<String, Text>) -> Annotation {
    a.into_iter()
        .map(|(k, t)| {
            let v = match t {
                Text::One(s) => vec![s],
                Text::Many(v) => v,
            };
            (k, v)
        })
        .collect()
}

fn notes_out(n: &Notes) -> BTreeMap<String, Text> {
    n.iter()
        .map(|(k, v)| {
            let t = match v {
                Note::Text(s) => Text::One(s.clone()),
                Note::List(v) => Text::Many(v.clone()),
            };
            (k.clone(), t)
        })
        .collect()
}

fn notes_in(n: BTreeMap<String, Text>) -> Notes {
    n.into_iter()
        .map(|(k, t)| {
            let v = match t {
                Text::One(s) => Note::Text(s),
                Text::Many(v) => Note::List(v),
            };
            (k, v)
        })
        .collect()
}

/// Ids from a str, a handle, or an iterable of them.
pub(crate) fn ids_arg(obj: &Bound<'_, PyAny>) -> PyResult<Vec<String>> {
    if let Some(id) = single_id(obj) {
        return Ok(vec![id]);
    }
    let mut ids = Vec::new();
    for item in obj.try_iter()? {
        let item = item?;
        ids.push(single_id(&item).ok_or_else(|| {
            PyTypeError::new_err(format!("expected an id (str) or a Reaction, Metabolite or Gene, got {}", type_name(&item)))
        })?);
    }
    Ok(ids)
}

fn single_id(obj: &Bound<'_, PyAny>) -> Option<String> {
    if let Ok(s) = obj.cast::<PyString>() {
        return s.to_cow().ok().map(|c| c.into_owned());
    }
    if let Ok(r) = obj.cast::<PyReaction>() {
        return Some(r.get().id.clone());
    }
    if let Ok(g) = obj.cast::<PyGene>() {
        return Some(g.get().id.clone());
    }
    if let Ok(m) = obj.cast::<PyMetabolite>() {
        return Some(m.get().id.clone());
    }
    None
}

fn type_name(obj: &Bound<'_, PyAny>) -> String {
    obj.get_type().name().map(|n| n.to_string()).unwrap_or_else(|_| "?".into())
}

#[pymethods]
impl PyModel {
    /// An empty model.
    #[new]
    #[pyo3(signature = (id = ""))]
    fn new(id: &str) -> PyModel {
        PyModel::from(Model::new(id))
    }

    #[getter]
    fn id(&self) -> &str {
        &self.inner.id
    }

    #[setter]
    fn set_id(&mut self, id: String) {
        self.edit().id = id;
    }

    #[getter]
    fn name(&self) -> &str {
        &self.inner.name
    }

    #[setter]
    fn set_name(&mut self, name: String) {
        self.edit().name = name;
    }

    /// Model cross-references. Assign the edited dictionary to save changes.
    #[getter]
    fn annotation(&self) -> BTreeMap<String, Text> {
        annotation_out(&self.inner.annotation)
    }

    #[setter]
    fn set_annotation(&mut self, value: BTreeMap<String, Text>) {
        self.edit().annotation = annotation_in(value);
    }

    /// Model notes. Assign the edited dictionary to save changes.
    #[getter]
    fn notes(&self) -> BTreeMap<String, Text> {
        notes_out(&self.inner.notes)
    }

    #[setter]
    fn set_notes(&mut self, value: BTreeMap<String, Text>) {
        self.edit().notes = notes_in(value);
    }

    /// The reactions: `model.reactions["PGK"]`, `len(model.reactions)`,
    /// `for r in model.reactions`.
    #[getter]
    fn reactions(slf: &Bound<'_, Self>) -> PyView {
        PyView { model: slf.clone().unbind(), kind: Kind::Reaction }
    }

    /// The metabolites: `model.metabolites["atp_c"]`.
    #[getter]
    fn metabolites(slf: &Bound<'_, Self>) -> PyView {
        PyView { model: slf.clone().unbind(), kind: Kind::Metabolite }
    }

    /// The genes: `model.genes["b2926"]`.
    #[getter]
    fn genes(slf: &Bound<'_, Self>) -> PyView {
        PyView { model: slf.clone().unbind(), kind: Kind::Gene }
    }

    /// The objective as `{reaction id: coefficient}`. Set it to a reaction
    /// id (or `Reaction`) to optimize that flux, or to a dict for a weighted
    /// sum; the direction (`objective_direction`) is kept.
    #[getter]
    fn objective<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let d = PyDict::new(py);
        for r in self.inner.reactions().iter().filter(|r| r.objective_coefficient != 0.0) {
            d.set_item(&r.id, r.objective_coefficient)?;
        }
        Ok(d)
    }

    #[setter]
    fn set_objective(slf: &Bound<'_, Self>, objective: &Bound<'_, PyAny>) -> PyResult<()> {
        let terms: Vec<(String, f64)> = if let Some(id) = single_id(objective) {
            vec![(id, 1.0)]
        } else if let Ok(d) = objective.cast::<PyDict>() {
            // A Python conversion hook may mutate the source dictionary.
            d.items()
                .iter()
                .map(|pair| {
                    let (k, v): (Bound<'_, PyAny>, Bound<'_, PyAny>) = pair.extract()?;
                    let id = single_id(&k).ok_or_else(|| PyTypeError::new_err("objective keys must be reaction ids"))?;
                    Ok((id, v.extract::<f64>()?))
                })
                .collect::<PyResult<_>>()?
        } else {
            return Err(PyTypeError::new_err(format!(
                "the objective is a reaction id or a dict of coefficients, not {}",
                type_name(objective)
            )));
        };
        // Conversion can call Python code that reads this same model.
        let mut model = slf.try_borrow_mut().map_err(busy)?;
        let maximize = model.inner.maximize;
        model.edit().set_objective(terms, maximize).or_raise()
    }

    /// `"max"` or `"min"`.
    #[getter]
    fn objective_direction(&self) -> &'static str {
        if self.inner.maximize { "max" } else { "min" }
    }

    #[setter]
    fn set_objective_direction(&mut self, direction: &str) -> PyResult<()> {
        self.edit().maximize = match direction {
            "max" | "maximize" => true,
            "min" | "minimize" => false,
            _ => return Err(PyValueError::new_err(format!("objective direction {direction:?} is not \"max\" or \"min\""))),
        };
        Ok(())
    }

    /// Adds a reaction written as an equation, e.g.
    /// `"3pg_c + atp_c <=> 13dpg_c + adp_c"` (`->`, `<-` or `<=>`; missing
    /// metabolites are added). The arrow sets the default bounds: `(0,
    /// 1000)`, `(-1000, 0)` or `(-1000, 1000)`.
    #[pyo3(signature = (id, equation, *, bounds = None, rule = None, name = None, subsystem = None, objective = None))]
    #[allow(clippy::too_many_arguments)]
    fn add_reaction(
        slf: &Bound<'_, Self>,
        id: &str,
        equation: &str,
        bounds: Option<(f64, f64)>,
        rule: Option<&str>,
        name: Option<String>,
        subsystem: Option<String>,
        objective: Option<f64>,
    ) -> PyResult<PyReaction> {
        let mut this = slf.try_borrow_mut().map_err(busy)?;
        // Validate before detaching a shared snapshot.
        if this.inner.reaction_index(id).is_some() {
            return Err(PyValueError::new_err(format!("the model already has a reaction {id:?}")));
        }
        if let Some((lo, hi)) = bounds {
            check_bounds(id, lo, hi)?;
        }
        if let Some(c) = objective {
            finite(id, c)?;
        }
        if let Some(rule) = rule {
            fluxome::gpr::Expr::parse(rule).map_err(|message| Error::Gpr { rule: rule.into(), message }).or_raise()?;
        }
        let mut r = this.edit().reaction(id, equation).or_raise()?;
        if let Some(b) = bounds {
            r = r.bounds(b);
        }
        if let Some(name) = name {
            r = r.name(name);
        }
        if let Some(subsystem) = subsystem {
            r = r.subsystem(subsystem);
        }
        if let Some(c) = objective {
            r = r.objective(c);
        }
        if let Some(rule) = rule {
            r = r.rule(rule).or_raise()?;
        }
        let index = r.index();
        Ok(PyReaction { model: slf.clone().unbind(), id: id.to_string(), index })
    }

    /// Writes the model by file extension: `.json`, `.xml` / `.sbml` (SBML
    /// Level 3 with fbc) or `.mat` (COBRA Toolbox).
    fn write(&self, py: Python<'_>, path: PathBuf) -> PyResult<()> {
        let m = &self.inner;
        crate::warn(py, fluxome::io::write_warnings(m, &path).or_raise()?)?;
        py.detach(|| fluxome::write(m, &path)).or_raise()
    }

    /// An independent copy.
    fn copy(&self) -> PyModel {
        Self::shared(Arc::clone(&self.inner))
    }

    fn __copy__(&self) -> PyModel {
        self.copy()
    }

    fn __deepcopy__(&self, _memo: &Bound<'_, PyAny>) -> PyModel {
        self.copy()
    }

    fn __enter__(slf: Bound<'_, Self>) -> PyResult<Bound<'_, Self>> {
        {
            let mut model = slf.try_borrow_mut().map_err(busy)?;
            let copy = Arc::clone(&model.inner);
            model.saved.push(copy);
        }
        Ok(slf)
    }

    #[pyo3(signature = (*_args))]
    fn __exit__(&mut self, _args: &Bound<'_, PyTuple>) -> bool {
        if let Some(m) = self.saved.pop() {
            self.inner = m;
        }
        false
    }

    fn __repr__(&self) -> String {
        let m = &self.inner;
        format!(
            "<Model {}: {} reactions, {} metabolites, {} genes>",
            if m.id.is_empty() { "(no id)" } else { &m.id },
            m.num_reactions(),
            m.num_metabolites(),
            m.num_genes()
        )
    }

    // ---- analyses ----

    /// Flux balance analysis: an optimal flux distribution for the
    /// objective. Raises `Infeasible` or `Unbounded` if there is none.
    #[pyo3(signature = (*, solver = None))]
    fn fba(&self, py: Python<'_>, solver: Option<&str>) -> PyResult<PySolution> {
        let solver = parse_solver(solver)?;
        let m = &self.inner;
        let lp = &self.lp;
        let sol = py
            .detach(|| -> Result<Solution, Error> {
                let key = structure_key(m, solver);
                let mut cache = match lp.try_lock() {
                    Ok(cache) => cache,
                    // a solve panicked: the cached LP may be half-changed
                    Err(TryLockError::Poisoned(e)) => {
                        lp.clear_poison();
                        let mut cache = e.into_inner();
                        *cache = None;
                        cache
                    }
                    // another thread solving the same model: use a fresh LP
                    Err(TryLockError::WouldBlock) => {
                        return match solver {
                            None => m.fba(),
                            Some(s) => m.problem_with(s)?.solve(),
                        };
                    }
                };
                match cache.as_mut() {
                    Some((k, p)) if *k == key => sync(p, m)?,
                    _ => {
                        let p = match solver {
                            None => m.problem(),
                            Some(s) => m.problem_with(s)?,
                        };
                        *cache = Some((key, p));
                    }
                }
                cache.as_mut().expect("just set").1.solve()
            })
            .or_raise()?;
        Ok(PySolution::new(sol, m))
    }

    /// Alias of `fba()`, as in cobrapy.
    #[pyo3(signature = (*, solver = None))]
    fn optimize(&self, py: Python<'_>, solver: Option<&str>) -> PyResult<PySolution> {
        self.fba(py, solver)
    }

    /// Parsimonious FBA: the optimal flux distribution with the least total
    /// flux, keeping the objective within `fraction` of its optimum.
    #[pyo3(signature = (fraction = 1.0, *, solver = None))]
    fn pfba(&self, py: Python<'_>, fraction: f64, solver: Option<&str>) -> PyResult<PySolution> {
        let solver = parse_solver(solver)?;
        let m = &self.inner;
        let sol = py
            .detach(|| {
                let mut p = m.pfba().fraction(fraction);
                if let Some(s) = solver {
                    p = p.solver(s);
                }
                p.run()
            })
            .or_raise()?;
        Ok(PySolution::new(sol, m))
    }

    /// Flux variability analysis: each reaction's `(min, max)` flux among
    /// the solutions within `fraction` of the optimum. `reactions` limits
    /// it to some reactions; `loopless=True` excludes ranges that only
    /// internal cycles reach (exact; may solve MILPs). Runs in parallel.
    #[pyo3(signature = (reactions = None, fraction = 1.0, *, loopless = false, solver = None))]
    fn fva(
        &self,
        py: Python<'_>,
        reactions: Option<&Bound<'_, PyAny>>,
        fraction: f64,
        loopless: bool,
        solver: Option<&str>,
    ) -> PyResult<PyFva> {
        let solver = parse_solver(solver)?;
        let reactions = reactions.map(ids_arg).transpose()?;
        let m = &self.inner;
        let r = py
            .detach(|| {
                let mut f = m.fva().fraction(fraction);
                if loopless {
                    f = f.loopless();
                }
                if let Some(r) = reactions {
                    f = f.reactions(r);
                }
                if let Some(s) = solver {
                    f = f.solver(s);
                }
                f.run()
            })
            .or_raise()?;
        Ok(PyFva { inner: r })
    }

    /// Deletes each gene in turn and re-optimizes. `genes` limits the scan
    /// to some genes; `reactions=True` deletes reactions instead (or pass
    /// reaction ids); `pairs=True` deletes every pair. `method` predicts
    /// each mutant with `"fba"`, `"moma"` (linear MOMA) or `"room"`.
    #[pyo3(signature = (genes = None, reactions = None, pairs = false, method = "fba", *, solver = None))]
    fn deletions(
        &self,
        py: Python<'_>,
        genes: Option<&Bound<'_, PyAny>>,
        reactions: Option<&Bound<'_, PyAny>>,
        pairs: bool,
        method: &str,
        solver: Option<&str>,
    ) -> PyResult<PyDeletions> {
        let solver = parse_solver(solver)?;
        let (delete_reactions, only) = match (genes, reactions) {
            (Some(_), Some(r)) if !r.is_instance_of::<PyBool>() || r.is_truthy()? => {
                return Err(PyValueError::new_err("give genes or reactions to delete, not both"));
            }
            (Some(g), _) => (false, Some(ids_arg(g)?)),
            (None, Some(r)) if r.is_instance_of::<PyBool>() => (r.is_truthy()?, None),
            (None, Some(r)) => (true, Some(ids_arg(r)?)),
            (None, None) => (false, None),
        };
        if !matches!(method, "fba" | "moma" | "room") {
            return Err(PyValueError::new_err(format!("method {method:?} is not \"fba\", \"moma\" or \"room\"")));
        }
        let m = &self.inner;
        let r = py
            .detach(|| {
                let mut d = m.deletions();
                if delete_reactions {
                    d = d.reactions();
                }
                if let Some(only) = only {
                    d = d.only(only);
                }
                if pairs {
                    d = d.pairs();
                }
                d = match method {
                    "moma" => d.moma(),
                    "room" => d.room(),
                    _ => d,
                };
                if let Some(s) = solver {
                    d = d.solver(s);
                }
                d.run()
            })
            .or_raise()?;
        Ok(PyDeletions { inner: r })
    }

    /// Samples `n` flux distributions uniformly from the feasible flux
    /// space (OptGP). `fraction` keeps the objective within that fraction
    /// of its optimum; the same `seed` gives the same samples.
    #[pyo3(signature = (n, thinning = 100, seed = 0, fraction = None, *, solver = None))]
    fn sample(
        &self,
        py: Python<'_>,
        n: usize,
        thinning: usize,
        seed: u64,
        fraction: Option<f64>,
        solver: Option<&str>,
    ) -> PyResult<PySamples> {
        let solver = parse_solver(solver)?;
        let m = &self.inner;
        let s = py
            .detach(|| {
                let mut s = m.sample(n).thinning(thinning).seed(seed);
                if let Some(f) = fraction {
                    s = s.fraction(f);
                }
                if let Some(solver) = solver {
                    s = s.solver(solver);
                }
                s.run()
            })
            .or_raise()?;
        Ok(PySamples { inner: s })
    }

    /// Raise ValueError for inconsistent IDs, references, bounds or coefficients.
    fn validate(&self) -> PyResult<()> {
        self.inner.validate().or_raise()
    }

    /// Quality checks (mass and charge balance, energy cycles, blocked
    /// reactions, ...). `flux=False` skips the checks that solve LPs.
    #[pyo3(signature = (flux = true, *, solver = None))]
    fn check(&self, py: Python<'_>, flux: bool, solver: Option<&str>) -> PyResult<PyReport> {
        let solver = parse_solver(solver)?;
        let m = &self.inner;
        let r = py
            .detach(|| {
                let mut c = m.check().flux(flux);
                if let Some(s) = solver {
                    c = c.solver(s);
                }
                c.run()
            })
            .or_raise()?;
        Ok(PyReport { inner: r })
    }

    /// The fluxes of `solution` without internal cycles (CycleFreeFlux):
    /// same exchanges and objective, every internal flux in the same
    /// direction and no larger.
    #[pyo3(signature = (solution, *, solver = None))]
    fn remove_loops(&self, py: Python<'_>, solution: PyRef<'_, PySolution>, solver: Option<&str>) -> PyResult<PySolution> {
        let solver = parse_solver(solver)?;
        let m = &self.inner;
        let reference = &solution.inner;
        let sol = py.detach(|| fluxome::analysis::loops::remove_loops_with(m, reference, solver)).or_raise()?;
        Ok(PySolution::new(sol, m))
    }

    /// What a solution takes up and secretes, with each exchange's share of
    /// the carbon. Without a solution, of the pFBA solution.
    #[pyo3(signature = (solution = None))]
    fn summary(&self, py: Python<'_>, solution: Option<PyRef<'_, PySolution>>) -> PyResult<PySummary> {
        let m = &self.inner;
        let s = match solution {
            Some(sol) => m.summary(&sol.inner),
            None => {
                let sol = py.detach(|| m.pfba().run()).or_raise()?;
                m.summary(&sol)
            }
        };
        Ok(PySummary { inner: s })
    }

    /// A copy of the model without these genes: every reaction whose rule
    /// fails without them is blocked.
    fn without_genes(&self, genes: &Bound<'_, PyAny>) -> PyResult<PyModel> {
        Ok(PyModel::from(self.inner.without_genes(ids_arg(genes)?).or_raise()?))
    }

    /// A copy of the model with these reactions blocked.
    fn without_reactions(&self, reactions: &Bound<'_, PyAny>) -> PyResult<PyModel> {
        Ok(PyModel::from(self.inner.without_reactions(ids_arg(reactions)?).or_raise()?))
    }

    /// Linear MOMA: the fluxes closest to `reference` (usually the wild
    /// type's pFBA solution) in the 1-norm. Call it on a mutant:
    /// `model.without_genes(["b4025"]).moma(model.pfba())`.
    #[pyo3(signature = (reference, *, solver = None))]
    fn moma(&self, py: Python<'_>, reference: PyRef<'_, PySolution>, solver: Option<&str>) -> PyResult<PySolution> {
        let solver = parse_solver(solver)?;
        let m = &self.inner;
        let w = &reference.inner;
        let sol = py
            .detach(|| {
                let mut x = m.moma(w);
                if let Some(s) = solver {
                    x = x.solver(s);
                }
                x.run()
            })
            .or_raise()?;
        Ok(PySolution::new(sol, m))
    }

    /// ROOM: the fluxes with the fewest significant changes from
    /// `reference` (outside `w ± (delta |w| + epsilon)`). A MILP;
    /// `linear=True` solves its LP relaxation.
    #[pyo3(signature = (reference, delta = 0.03, epsilon = 0.001, linear = false, *, solver = None))]
    fn room(
        &self,
        py: Python<'_>,
        reference: PyRef<'_, PySolution>,
        delta: f64,
        epsilon: f64,
        linear: bool,
        solver: Option<&str>,
    ) -> PyResult<PySolution> {
        let solver = parse_solver(solver)?;
        let m = &self.inner;
        let w = &reference.inner;
        let sol = py
            .detach(|| {
                let mut x = m.room(w).delta(delta).epsilon(epsilon);
                if linear {
                    x = x.linear();
                }
                if let Some(s) = solver {
                    x = x.solver(s);
                }
                x.run()
            })
            .or_raise()?;
        Ok(PySolution::new(sol, m))
    }

    // ---- gene expression ----

    /// E-Flux: scales each reaction's bounds by its expression relative to
    /// `normalize` (`"max"`, a percentile like `"p95"`, or a number), then
    /// optimizes the objective. `pfba=True` returns the optimum with the
    /// least total flux. `expression` is an `Expression`, a dict or a
    /// pandas `Series`; `and_` and `or_` combine genes in rules (`"min"`,
    /// `"max"` or `"sum"`).
    #[pyo3(signature = (expression, normalize = None, pfba = false, and_ = "min", or_ = "sum", *, solver = None))]
    #[allow(clippy::too_many_arguments)]
    fn eflux(
        &self,
        py: Python<'_>,
        expression: &Bound<'_, PyAny>,
        normalize: Option<&Bound<'_, PyAny>>,
        pfba: bool,
        and_: &str,
        or_: &str,
        solver: Option<&str>,
    ) -> PyResult<PySolution> {
        let solver = parse_solver(solver)?;
        let expr = expression_arg(expression)?;
        let normalize = normalize.map(normalize_arg).transpose()?.unwrap_or(fluxome::Normalize::Max);
        let (and, or) = (combine(and_, "and_")?, combine(or_, "or_")?);
        let m = &self.inner;
        let sol = py
            .detach(|| {
                let mut e = m.eflux(&expr).normalize(normalize).pfba(pfba).rules(and, or);
                if let Some(s) = solver {
                    e = e.solver(s);
                }
                e.run()
            })
            .or_raise()?;
        Ok(PySolution::new(sol, m))
    }

    /// GIMME: minimizes the flux through reactions expressed below
    /// `threshold` (default: the median reaction value), weighted by how
    /// far below, keeping the objective within `fraction` of its optimum.
    #[pyo3(signature = (expression, threshold = None, fraction = 0.9, and_ = "min", or_ = "sum", *, solver = None))]
    #[allow(clippy::too_many_arguments)]
    fn gimme(
        &self,
        py: Python<'_>,
        expression: &Bound<'_, PyAny>,
        threshold: Option<f64>,
        fraction: f64,
        and_: &str,
        or_: &str,
        solver: Option<&str>,
    ) -> PyResult<PyGimme> {
        let solver = parse_solver(solver)?;
        let expr = expression_arg(expression)?;
        let (and, or) = (combine(and_, "and_")?, combine(or_, "or_")?);
        let m = &self.inner;
        let r = py
            .detach(|| {
                let mut g = m.gimme(&expr).fraction(fraction).rules(and, or);
                if let Some(t) = threshold {
                    g = g.threshold(t);
                }
                if let Some(s) = solver {
                    g = g.solver(s);
                }
                g.run()
            })
            .or_raise()?;
        let solution = Py::new(py, PySolution::new(r.solution.clone(), m))?;
        Ok(PyGimme { solution, inner: r })
    }

    /// iMAT: the fluxes in which the most reactions expressed at least
    /// `high` carry flux (at least `epsilon`) and the most expressed at
    /// most `low` carry none (defaults: the 75th and 25th percentiles of
    /// the reaction values). A MILP; the model's objective isn't optimized.
    /// `time_limit` (seconds) stops the search and keeps the best solution
    /// found; `result.solution.status` is then `"feasible"`.
    #[pyo3(signature = (expression, low = None, high = None, epsilon = 1.0, and_ = "min", or_ = "sum", *, time_limit = None, solver = None))]
    #[allow(clippy::too_many_arguments)]
    fn imat(
        &self,
        py: Python<'_>,
        expression: &Bound<'_, PyAny>,
        low: Option<f64>,
        high: Option<f64>,
        epsilon: f64,
        and_: &str,
        or_: &str,
        time_limit: Option<f64>,
        solver: Option<&str>,
    ) -> PyResult<PyImat> {
        let solver = parse_solver(solver)?;
        let expr = expression_arg(expression)?;
        let (and, or) = (combine(and_, "and_")?, combine(or_, "or_")?);
        let m = &self.inner;
        let r = py
            .detach(|| {
                let mut i = m.imat(&expr).epsilon(epsilon).rules(and, or);
                if let Some(l) = low {
                    i = i.low(l);
                }
                if let Some(h) = high {
                    i = i.high(h);
                }
                if let Some(t) = time_limit {
                    i = i.time_limit(std::time::Duration::from_secs_f64(t));
                }
                if let Some(s) = solver {
                    i = i.solver(s);
                }
                i.run()
            })
            .or_raise()?;
        let solution = Py::new(py, PySolution::new(r.solution.clone(), m))?;
        Ok(PyImat { solution, inner: r })
    }

    // ---- envelopes, media, gap-filling, dynamic FBA ----

    /// The production envelope of `target`: its minimum and maximum flux
    /// over a grid of `points` values per x axis. `x` is the objective
    /// (usually growth) unless given; several x reactions give a grid of
    /// all combinations, the last varying fastest. Carbon yields count
    /// `carbon_sources` (default: the carbon uptakes of an optimum).
    #[pyo3(signature = (target, x = None, points = 20, carbon_sources = None, *, solver = None))]
    fn envelope(
        &self,
        py: Python<'_>,
        target: &Bound<'_, PyAny>,
        x: Option<&Bound<'_, PyAny>>,
        points: usize,
        carbon_sources: Option<&Bound<'_, PyAny>>,
        solver: Option<&str>,
    ) -> PyResult<PyEnvelope> {
        let solver = parse_solver(solver)?;
        let target = single_id(target).ok_or_else(|| PyTypeError::new_err("the target is a reaction id or Reaction"))?;
        let x = x.map(ids_arg).transpose()?;
        let carbon_sources = carbon_sources.map(ids_arg).transpose()?;
        let m = &self.inner;
        let r = py
            .detach(|| {
                let mut e = m.envelope(target.as_str()).points(points);
                if let Some(x) = x {
                    e = e.x(x);
                }
                if let Some(c) = carbon_sources {
                    e = e.carbon_sources(c);
                }
                if let Some(s) = solver {
                    e = e.solver(s);
                }
                e.run()
            })
            .or_raise()?;
        Ok(PyEnvelope { inner: r })
    }

    /// The phenotype phase plane of two reactions (usually two uptakes):
    /// the objective's optimum over a `points` x `points` grid of their
    /// fluxes, with the shadow prices at each point.
    #[pyo3(signature = (x, y, points = 20, *, solver = None))]
    fn phase_plane(
        &self,
        py: Python<'_>,
        x: &Bound<'_, PyAny>,
        y: &Bound<'_, PyAny>,
        points: usize,
        solver: Option<&str>,
    ) -> PyResult<PyPhasePlane> {
        let solver = parse_solver(solver)?;
        let id = |a: &Bound<'_, PyAny>| single_id(a).ok_or_else(|| PyTypeError::new_err("axes are reaction ids or Reactions"));
        let (x, y) = (id(x)?, id(y)?);
        let m = &self.inner;
        let r = py
            .detach(|| {
                let mut p = m.phase_plane(x.as_str(), y.as_str()).points(points);
                if let Some(s) = solver {
                    p = p.solver(s);
                }
                p.run()
            })
            .or_raise()?;
        Ok(PyPhasePlane { inner: r, metabolites: m.metabolite_ids().clone() })
    }

    /// The least medium that allows `growth`: the least total uptake (an
    /// LP), or with `minimize_components=True` the fewest uptakes (a
    /// MILP). `alternatives=k` returns a list of up to `k` media with the
    /// fewest uptakes instead (and implies `minimize_components`).
    #[pyo3(signature = (growth = 0.1, minimize_components = false, alternatives = None, *, solver = None))]
    fn minimal_medium(
        &self,
        py: Python<'_>,
        growth: f64,
        minimize_components: bool,
        alternatives: Option<usize>,
        solver: Option<&str>,
    ) -> PyResult<Py<PyAny>> {
        let solver = parse_solver(solver)?;
        let m = &self.inner;
        let search = || {
            let mut s = m.minimal_medium().growth(growth);
            if minimize_components {
                s = s.minimize_components();
            }
            if let Some(solver) = solver {
                s = s.solver(solver);
            }
            s
        };
        match alternatives {
            None => {
                let medium = py.detach(|| search().run()).or_raise()?;
                Ok(Py::new(py, PyMedium { inner: medium })?.into_any())
            }
            Some(k) => {
                let media = py.detach(|| search().alternatives(k)).or_raise()?;
                let media: Vec<PyMedium> = media.into_iter().map(|inner| PyMedium { inner }).collect();
                Ok(media.into_pyobject(py)?.into_any().unbind())
            }
        }
    }

    /// The fewest reactions of `universal` (a `Model`) to add so that the
    /// objective reaches `growth` (default: 1% of its optimum with the
    /// whole database added). Returns up to `alternatives` solutions, each
    /// a list of reaction ids. `exchanges=True` also offers an exchange
    /// for every metabolite.
    #[pyo3(signature = (universal, growth = None, alternatives = 1, exchanges = false, *, solver = None))]
    fn gapfill(
        &self,
        py: Python<'_>,
        universal: PyRef<'_, PyModel>,
        growth: Option<f64>,
        alternatives: usize,
        exchanges: bool,
        solver: Option<&str>,
    ) -> PyResult<Vec<Vec<String>>> {
        let solver = parse_solver(solver)?;
        let (m, u) = (&self.inner, &universal.inner);
        py.detach(|| {
            let mut g = m.gapfill(u).alternatives(alternatives).exchanges(exchanges);
            if let Some(x) = growth {
                g = g.growth(x);
            }
            if let Some(s) = solver {
                g = g.solver(s);
            }
            g.run()
        })
        .or_raise()
    }

    /// Dynamic FBA of a batch culture. `metabolites` maps exchange ids to
    /// starting concentrations (mmol/L) to track; `uptake` maps tracked
    /// exchanges to Michaelis-Menten `(vmax, km)`. Starts at `biomass`
    /// gDW/L and steps `step` hours until `until`, or until growth stops.
    #[pyo3(signature = (metabolites, uptake = None, biomass = 0.01, step = 0.1, until = 10.0, *, solver = None))]
    #[allow(clippy::too_many_arguments)]
    fn dfba(
        &self,
        py: Python<'_>,
        metabolites: &Bound<'_, PyDict>,
        uptake: Option<&Bound<'_, PyDict>>,
        biomass: f64,
        step: f64,
        until: f64,
        solver: Option<&str>,
    ) -> PyResult<PyDfba> {
        let solver = parse_solver(solver)?;
        let key = |k: &Bound<'_, PyAny>| single_id(k).ok_or_else(|| PyTypeError::new_err("dFBA keys are exchange ids"));
        let tracked: Vec<(String, f64)> =
            metabolites.iter().map(|(k, v)| Ok((key(&k)?, v.extract()?))).collect::<PyResult<_>>()?;
        let kinetics: Vec<(String, (f64, f64))> = match uptake {
            Some(u) => u.iter().map(|(k, v)| Ok((key(&k)?, v.extract()?))).collect::<PyResult<_>>()?,
            None => Vec::new(),
        };
        let m = &self.inner;
        let r = py
            .detach(|| {
                let mut d = m.dfba().biomass(biomass).step(step).until(until);
                for (id, c) in &tracked {
                    d = d.metabolite(id, *c);
                }
                for (id, (vmax, km)) in &kinetics {
                    d = d.uptake(id, *vmax, *km);
                }
                if let Some(s) = solver {
                    d = d.solver(s);
                }
                d.run()
            })
            .or_raise()?;
        Ok(PyDfba { inner: r })
    }

    /// Geometric FBA: the unique optimal flux distribution at the center of
    /// the optimal face.
    #[pyo3(signature = (*, solver = None))]
    fn geometric_fba(&self, py: Python<'_>, solver: Option<&str>) -> PyResult<PySolution> {
        let solver = parse_solver(solver)?;
        let m = &self.inner;
        let sol = py
            .detach(|| {
                let mut g = m.geometric_fba();
                if let Some(s) = solver {
                    g = g.solver(s);
                }
                g.run()
            })
            .or_raise()?;
        Ok(PySolution::new(sol, m))
    }

    /// OptKnock: up to `max_knockouts` reaction knockouts that maximize
    /// `target` when the cell maximizes growth. Returns a dict with
    /// `knockouts`, `growth`, `production` (the most product at maximal
    /// growth) and `guaranteed` (the least).
    #[pyo3(signature = (target, max_knockouts = 1, min_growth = 0.0, candidates = None, *, solver = None))]
    fn optknock<'py>(
        &self,
        py: Python<'py>,
        target: &Bound<'py, PyAny>,
        max_knockouts: usize,
        min_growth: f64,
        candidates: Option<&Bound<'py, PyAny>>,
        solver: Option<&str>,
    ) -> PyResult<Bound<'py, PyDict>> {
        let solver = parse_solver(solver)?;
        let target = ids_arg(target)?.into_iter().next().ok_or_else(|| PyValueError::new_err("no target"))?;
        let candidates = candidates.map(ids_arg).transpose()?;
        let m = &self.inner;
        let d = py
            .detach(|| {
                let mut ok = m.optknock(target.as_str()).max_knockouts(max_knockouts).min_growth(min_growth);
                if let Some(c) = candidates {
                    ok = ok.candidates(c);
                }
                if let Some(s) = solver {
                    ok = ok.solver(s);
                }
                ok.run()
            })
            .or_raise()?;
        let out = PyDict::new(py);
        out.set_item("knockouts", d.knockouts)?;
        out.set_item("growth", d.growth)?;
        out.set_item("production", d.production)?;
        out.set_item("guaranteed", d.guaranteed)?;
        Ok(out)
    }

    /// FASTCC: the ids of the reactions that can carry flux.
    #[pyo3(signature = (*, epsilon = 1e-4, solver = None))]
    fn fastcc(&self, py: Python<'_>, epsilon: f64, solver: Option<&str>) -> PyResult<Vec<String>> {
        let solver = parse_solver(solver)?;
        let m = &self.inner;
        py.detach(|| {
            let mut f = m.fastcc().epsilon(epsilon);
            if let Some(s) = solver {
                f = f.solver(s);
            }
            f.run()
        })
        .or_raise()
    }

    /// FASTCORE: the ids of a small consistent subnetwork containing the
    /// `core` reactions (ids or `Reaction`s). Run on a consistent model
    /// (see `fastcc`).
    #[pyo3(signature = (core, *, epsilon = 1e-4, solver = None))]
    fn fastcore(&self, py: Python<'_>, core: &Bound<'_, PyAny>, epsilon: f64, solver: Option<&str>) -> PyResult<Vec<String>> {
        let solver = parse_solver(solver)?;
        let core = ids_arg(core)?;
        let m = &self.inner;
        py.detach(|| {
            let mut f = m.fastcore(core).epsilon(epsilon);
            if let Some(s) = solver {
                f = f.solver(s);
            }
            f.run()
        })
        .or_raise()
    }

    // ---- editing ----

    /// Removes reactions (ids or `Reaction`s). Metabolites and genes stay.
    /// Undone by `with model:` like any other change.
    fn remove_reactions(&mut self, reactions: &Bound<'_, PyAny>) -> PyResult<()> {
        let ids = ids_arg(reactions)?;
        self.edit().remove_reactions(ids).or_raise()
    }

    /// Removes constraints by id. Undone by `with model:`.
    fn remove_constraints(&mut self, constraints: &Bound<'_, PyAny>) -> PyResult<()> {
        let ids = ids_arg(constraints)?;
        self.edit().remove_constraints(ids).or_raise()
    }

    /// The exchange reactions' ids: boundary reactions of the external
    /// compartment, without demands and sinks.
    #[getter]
    fn exchanges(&self) -> Vec<String> {
        self.inner.exchanges().into_iter().map(|j| self.inner.reactions()[j].id.clone()).collect()
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Kind {
    Reaction,
    Metabolite,
    Gene,
}

impl Kind {
    fn plural(self) -> &'static str {
        match self {
            Kind::Reaction => "reactions",
            Kind::Metabolite => "metabolites",
            Kind::Gene => "genes",
        }
    }

    fn ids(self, m: &Model) -> &fluxome::Ids {
        match self {
            Kind::Reaction => m.reaction_ids(),
            Kind::Metabolite => m.metabolite_ids(),
            Kind::Gene => m.gene_ids(),
        }
    }
}

/// A handle of kind `kind` to entity `index` of `model`.
fn handle(py: Python<'_>, model: &Py<PyModel>, kind: Kind, index: usize, id: &str) -> PyResult<Py<PyAny>> {
    let (model, id) = (model.clone_ref(py), id.to_string());
    Ok(match kind {
        Kind::Reaction => Py::new(py, PyReaction { model, id, index })?.into_any(),
        Kind::Metabolite => Py::new(py, PyMetabolite { model, id, index })?.into_any(),
        Kind::Gene => Py::new(py, PyGene { model, id, index })?.into_any(),
    })
}

/// The reactions, metabolites or genes of a model, by id or position:
/// `model.reactions["PGK"]`, `model.reactions[0]`, `"PGK" in
/// model.reactions`, `len(model.reactions)`.
#[pyclass(name = "View", module = "fluxome", frozen)]
pub struct PyView {
    model: Py<PyModel>,
    kind: Kind,
}

impl PyView {
    fn index(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<(usize, String)> {
        let m = self.model.borrow(py);
        let ids = self.kind.ids(&m.inner);
        if let Some(id) = single_id(key) {
            let i = ids.require(id.as_str()).or_raise()?;
            return Ok((i, id));
        }
        if let Ok(i) = key.extract::<isize>() {
            let n = ids.len() as isize;
            let j = if i < 0 { i + n } else { i };
            if !(0..n).contains(&j) {
                return Err(PyIndexError::new_err(format!("{} index {i} out of range ({n} {})", self.kind.plural(), n)));
            }
            return Ok((j as usize, ids.id(j as usize).to_string()));
        }
        Err(PyTypeError::new_err(format!("index {} by id (str) or position (int), not {}", self.kind.plural(), type_name(key))))
    }
}

#[pymethods]
impl PyView {
    fn __len__(&self, py: Python<'_>) -> usize {
        self.kind.ids(&self.model.borrow(py).inner).len()
    }

    fn __getitem__(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        let (i, id) = self.index(py, key)?;
        handle(py, &self.model, self.kind, i, &id)
    }

    /// The entity with this id, as cobrapy's `DictList.get_by_id`.
    fn get_by_id(&self, py: Python<'_>, id: &str) -> PyResult<Py<PyAny>> {
        self.__getitem__(py, PyString::new(py, id).as_any())
    }

    /// The entity with this id, or `default`.
    #[pyo3(signature = (id, default = None))]
    fn get(&self, py: Python<'_>, id: &str, default: Option<Py<PyAny>>) -> PyResult<Py<PyAny>> {
        let i = self.kind.ids(&self.model.borrow(py).inner).get(id);
        match i {
            Some(i) => handle(py, &self.model, self.kind, i, id),
            None => Ok(default.unwrap_or_else(|| py.None())),
        }
    }

    fn __contains__(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> bool {
        single_id(key).is_some_and(|id| self.kind.ids(&self.model.borrow(py).inner).get(&id).is_some())
    }

    /// The ids, in model order.
    fn ids(&self, py: Python<'_>) -> Vec<String> {
        self.kind.ids(&self.model.borrow(py).inner).iter().map(str::to_string).collect()
    }

    /// The ids, in model order (as a dict's `keys()`).
    fn keys(&self, py: Python<'_>) -> Vec<String> {
        self.ids(py)
    }

    fn __iter__(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let ids = self.ids(py);
        let handles =
            ids.iter().enumerate().map(|(i, id)| handle(py, &self.model, self.kind, i, id)).collect::<PyResult<Vec<_>>>()?;
        Ok(handles.into_pyobject(py)?.try_iter()?.into_any().unbind())
    }

    fn __repr__(&self, py: Python<'_>) -> String {
        format!("<{} {}>", self.__len__(py), self.kind.plural())
    }
}

/// Where a handle's entity is now: at its index, unless the model changed
/// (`with model:` restored an older state).
fn locate(ids: &fluxome::Ids, id: &str, index: usize, kind: &str) -> PyResult<usize> {
    if index < ids.len() && ids.id(index) == id {
        return Ok(index);
    }
    ids.get(id).ok_or_else(|| PyRuntimeError::new_err(format!("{kind} {id:?} is no longer in the model")))
}

/// A reaction of a model. Reading a property reads the model; setting one
/// (`r.lower_bound = 0`) changes it.
#[pyclass(name = "Reaction", module = "fluxome", frozen)]
pub struct PyReaction {
    model: Py<PyModel>,
    id: String,
    index: usize,
}

impl PyReaction {
    fn read<R>(&self, py: Python<'_>, f: impl FnOnce(&Model, usize) -> R) -> PyResult<R> {
        let m = self.model.borrow(py);
        let j = locate(m.inner.reaction_ids(), &self.id, self.index, "reaction")?;
        Ok(f(&m.inner, j))
    }

    fn write<R>(&self, py: Python<'_>, f: impl FnOnce(&mut Model, usize) -> PyResult<R>) -> PyResult<R> {
        let mut m = self.model.try_borrow_mut(py).map_err(busy)?;
        let j = locate(m.inner.reaction_ids(), &self.id, self.index, "reaction")?;
        f(m.edit(), j)
    }

    fn set_bounds(&self, py: Python<'_>, lower: Option<f64>, upper: Option<f64>) -> PyResult<()> {
        self.write(py, |m, j| {
            let r = &m.reactions()[j];
            m.set_bounds(j, (lower.unwrap_or(r.lower_bound), upper.unwrap_or(r.upper_bound))).or_raise()
        })
    }
}

#[pymethods]
impl PyReaction {
    #[getter]
    fn id(&self) -> &str {
        &self.id
    }

    #[getter]
    fn name(&self, py: Python<'_>) -> PyResult<String> {
        self.read(py, |m, j| m.reactions()[j].name.clone())
    }

    #[setter]
    fn set_name(&self, py: Python<'_>, name: String) -> PyResult<()> {
        self.write(py, |m, j| {
            m.reactions_mut()[j].name = name;
            Ok(())
        })
    }

    /// Cross-references by namespace, e.g. `{"ec-code": ["2.7.2.3"],
    /// "sbo": "SBO:0000176"}`, as in cobrapy; a copy: assign a dict (values a
    /// str or a list) to change them.
    #[getter]
    fn annotation(&self, py: Python<'_>) -> PyResult<BTreeMap<String, Text>> {
        self.read(py, |m, j| annotation_out(&m.reactions()[j].annotation))
    }

    #[setter]
    fn set_annotation(&self, py: Python<'_>, annotation: BTreeMap<String, Text>) -> PyResult<()> {
        self.write(py, |m, j| {
            m.reactions_mut()[j].annotation = annotation_in(annotation);
            Ok(())
        })
    }

    /// Free-form notes, e.g. `{"original_bigg_ids": ["PGK"]}`; a copy:
    /// assign a dict to change them.
    #[getter]
    fn notes(&self, py: Python<'_>) -> PyResult<BTreeMap<String, Text>> {
        self.read(py, |m, j| notes_out(&m.reactions()[j].notes))
    }

    #[setter]
    fn set_notes(&self, py: Python<'_>, notes: BTreeMap<String, Text>) -> PyResult<()> {
        self.write(py, |m, j| {
            m.reactions_mut()[j].notes = notes_in(notes);
            Ok(())
        })
    }

    #[getter]
    fn lower_bound(&self, py: Python<'_>) -> PyResult<f64> {
        self.read(py, |m, j| m.reactions()[j].lower_bound)
    }

    #[setter]
    fn set_lower_bound(&self, py: Python<'_>, lower: f64) -> PyResult<()> {
        self.set_bounds(py, Some(lower), None)
    }

    #[getter]
    fn upper_bound(&self, py: Python<'_>) -> PyResult<f64> {
        self.read(py, |m, j| m.reactions()[j].upper_bound)
    }

    #[setter]
    fn set_upper_bound(&self, py: Python<'_>, upper: f64) -> PyResult<()> {
        self.set_bounds(py, None, Some(upper))
    }

    /// `(lower_bound, upper_bound)`; set both at once with
    /// `r.bounds = (-10, 10)`.
    #[getter]
    fn bounds(&self, py: Python<'_>) -> PyResult<(f64, f64)> {
        self.read(py, |m, j| (m.reactions()[j].lower_bound, m.reactions()[j].upper_bound))
    }

    #[setter(bounds)]
    fn set_bounds_pair(&self, py: Python<'_>, bounds: (f64, f64)) -> PyResult<()> {
        self.set_bounds(py, Some(bounds.0), Some(bounds.1))
    }

    /// The gene rule, e.g. `"b0351 or b1241"` (`""` if none). Setting it
    /// adds genes the model doesn't have.
    #[getter]
    fn gene_rule(&self, py: Python<'_>) -> PyResult<String> {
        self.read(py, |m, j| m.gene_rule(j))
    }

    #[setter]
    fn set_gene_rule(&self, py: Python<'_>, rule: &str) -> PyResult<()> {
        self.write(py, |m, j| m.set_gene_rule(j, rule).or_raise())
    }

    /// cobrapy's name for `gene_rule`.
    #[getter]
    fn gene_reaction_rule(&self, py: Python<'_>) -> PyResult<String> {
        self.gene_rule(py)
    }

    #[setter]
    fn set_gene_reaction_rule(&self, py: Python<'_>, rule: &str) -> PyResult<()> {
        self.set_gene_rule(py, rule)
    }

    /// The genes of the rule.
    #[getter]
    fn genes(&self, py: Python<'_>) -> PyResult<Vec<Py<PyAny>>> {
        let genes = self.read(py, |m, j| {
            let mut g = m.reactions()[j].gpr.as_ref().map(|g| g.genes()).unwrap_or_default();
            g.sort_unstable();
            g.dedup();
            g.into_iter().map(|i| (i, m.genes()[i].id.clone())).collect::<Vec<_>>()
        })?;
        genes.iter().map(|(i, id)| handle(py, &self.model, Kind::Gene, *i, id)).collect()
    }

    /// The reaction as an equation, e.g. `"3pg_c + atp_c <=> 13dpg_c + adp_c"`.
    #[getter]
    fn equation(&self, py: Python<'_>) -> PyResult<String> {
        self.read(py, |m, j| m.equation(j))?.or_raise()
    }

    /// cobrapy's name for `equation`.
    #[getter]
    fn reaction(&self, py: Python<'_>) -> PyResult<String> {
        self.equation(py)
    }

    #[getter]
    fn subsystem(&self, py: Python<'_>) -> PyResult<String> {
        self.read(py, |m, j| m.reactions()[j].subsystem.clone())
    }

    #[setter]
    fn set_subsystem(&self, py: Python<'_>, subsystem: String) -> PyResult<()> {
        self.write(py, |m, j| {
            m.reactions_mut()[j].subsystem = subsystem;
            Ok(())
        })
    }

    /// `{metabolite id: coefficient}`, negative for substrates.
    #[getter]
    fn metabolites<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let terms = self.read(py, |m, j| {
            m.reactions()[j].metabolites.iter().map(|&(i, c)| (m.metabolites()[i].id.clone(), c)).collect::<Vec<_>>()
        })?;
        let d = PyDict::new(py);
        for (id, c) in terms {
            d.set_item(id, c)?;
        }
        Ok(d)
    }

    #[getter]
    fn objective_coefficient(&self, py: Python<'_>) -> PyResult<f64> {
        self.read(py, |m, j| m.reactions()[j].objective_coefficient)
    }

    #[setter]
    fn set_objective_coefficient(&self, py: Python<'_>, c: f64) -> PyResult<()> {
        self.write(py, |m, j| {
            finite(&m.reactions()[j].id, c)?;
            m.reactions_mut()[j].objective_coefficient = c;
            Ok(())
        })
    }

    /// Whether the flux can be negative and positive.
    #[getter]
    fn reversibility(&self, py: Python<'_>) -> PyResult<bool> {
        self.read(py, |m, j| m.reactions()[j].is_reversible())
    }

    /// Whether this is an exchange, demand or sink (one metabolite).
    #[getter]
    fn boundary(&self, py: Python<'_>) -> PyResult<bool> {
        self.read(py, |m, j| m.reactions()[j].is_boundary())
    }

    /// Blocks the reaction: bounds `(0, 0)`.
    fn knock_out(&self, py: Python<'_>) -> PyResult<()> {
        self.set_bounds(py, Some(0.0), Some(0.0))
    }

    fn __eq__(&self, other: &Bound<'_, PyAny>) -> bool {
        other.cast::<PyReaction>().is_ok_and(|o| o.get().id == self.id && o.get().model.is(&self.model))
    }

    fn __hash__(&self) -> u64 {
        use std::hash::{Hash, Hasher};
        let mut h = std::collections::hash_map::DefaultHasher::new();
        self.id.hash(&mut h);
        h.finish()
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        Ok(format!("<Reaction {}: {}>", self.id, self.equation(py).unwrap_or_default()))
    }
}

/// A metabolite of a model; setting a property changes the model.
#[pyclass(name = "Metabolite", module = "fluxome", frozen)]
pub struct PyMetabolite {
    model: Py<PyModel>,
    id: String,
    index: usize,
}

impl PyMetabolite {
    fn read<R>(&self, py: Python<'_>, f: impl FnOnce(&Model, usize) -> R) -> PyResult<R> {
        let m = self.model.borrow(py);
        let i = locate(m.inner.metabolite_ids(), &self.id, self.index, "metabolite")?;
        Ok(f(&m.inner, i))
    }

    fn write(&self, py: Python<'_>, f: impl FnOnce(&mut fluxome::Metabolite)) -> PyResult<()> {
        let mut m = self.model.try_borrow_mut(py).map_err(busy)?;
        let i = locate(m.inner.metabolite_ids(), &self.id, self.index, "metabolite")?;
        f(&mut m.edit().metabolites_mut()[i]);
        Ok(())
    }
}

#[pymethods]
impl PyMetabolite {
    #[getter]
    fn id(&self) -> &str {
        &self.id
    }

    #[getter]
    fn name(&self, py: Python<'_>) -> PyResult<String> {
        self.read(py, |m, i| m.metabolites()[i].name.clone())
    }

    #[setter]
    fn set_name(&self, py: Python<'_>, name: String) -> PyResult<()> {
        self.write(py, |x| x.name = name)
    }

    /// Cross-references by namespace, e.g. `{"chebi": ["CHEBI:30616"]}`, as
    /// in cobrapy; a copy: assign a dict to change them.
    #[getter]
    fn annotation(&self, py: Python<'_>) -> PyResult<BTreeMap<String, Text>> {
        self.read(py, |m, i| annotation_out(&m.metabolites()[i].annotation))
    }

    #[setter]
    fn set_annotation(&self, py: Python<'_>, annotation: BTreeMap<String, Text>) -> PyResult<()> {
        self.write(py, |x| x.annotation = annotation_in(annotation))
    }

    /// Free-form notes; a copy: assign a dict to change them.
    #[getter]
    fn notes(&self, py: Python<'_>) -> PyResult<BTreeMap<String, Text>> {
        self.read(py, |m, i| notes_out(&m.metabolites()[i].notes))
    }

    #[setter]
    fn set_notes(&self, py: Python<'_>, notes: BTreeMap<String, Text>) -> PyResult<()> {
        self.write(py, |x| x.notes = notes_in(notes))
    }

    #[getter]
    fn compartment(&self, py: Python<'_>) -> PyResult<String> {
        self.read(py, |m, i| m.metabolites()[i].compartment.clone())
    }

    #[setter]
    fn set_compartment(&self, py: Python<'_>, compartment: String) -> PyResult<()> {
        self.write(py, |x| x.compartment = compartment)
    }

    /// The chemical formula, e.g. `"C6H12O6"`, or `None`.
    #[getter]
    fn formula(&self, py: Python<'_>) -> PyResult<Option<String>> {
        self.read(py, |m, i| m.metabolites()[i].formula.clone())
    }

    #[setter]
    fn set_formula(&self, py: Python<'_>, formula: Option<String>) -> PyResult<()> {
        self.write(py, |x| x.formula = formula)
    }

    #[getter]
    fn charge(&self, py: Python<'_>) -> PyResult<Option<i32>> {
        self.read(py, |m, i| m.metabolites()[i].charge)
    }

    #[setter]
    fn set_charge(&self, py: Python<'_>, charge: Option<i32>) -> PyResult<()> {
        self.write(py, |x| x.charge = charge)
    }

    /// The reactions it takes part in.
    #[getter]
    fn reactions(&self, py: Python<'_>) -> PyResult<Vec<Py<PyAny>>> {
        let rs = self.read(py, |m, i| {
            m.reactions()
                .iter()
                .enumerate()
                .filter(|(_, r)| r.metabolites.iter().any(|&(k, _)| k == i))
                .map(|(j, r)| (j, r.id.clone()))
                .collect::<Vec<_>>()
        })?;
        rs.iter().map(|(j, id)| handle(py, &self.model, Kind::Reaction, *j, id)).collect()
    }

    fn __eq__(&self, other: &Bound<'_, PyAny>) -> bool {
        other.cast::<PyMetabolite>().is_ok_and(|o| o.get().id == self.id && o.get().model.is(&self.model))
    }

    fn __hash__(&self) -> u64 {
        use std::hash::{Hash, Hasher};
        let mut h = std::collections::hash_map::DefaultHasher::new();
        self.id.hash(&mut h);
        h.finish()
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        let name = self.name(py)?;
        Ok(if name.is_empty() { format!("<Metabolite {}>", self.id) } else { format!("<Metabolite {}: {name}>", self.id) })
    }
}

/// A gene of a model.
#[pyclass(name = "Gene", module = "fluxome", frozen)]
pub struct PyGene {
    model: Py<PyModel>,
    id: String,
    index: usize,
}

impl PyGene {
    fn read<R>(&self, py: Python<'_>, f: impl FnOnce(&Model, usize) -> R) -> PyResult<R> {
        let m = self.model.borrow(py);
        let g = locate(m.inner.gene_ids(), &self.id, self.index, "gene")?;
        Ok(f(&m.inner, g))
    }

    fn write(&self, py: Python<'_>, f: impl FnOnce(&mut fluxome::Gene)) -> PyResult<()> {
        let mut m = self.model.try_borrow_mut(py).map_err(busy)?;
        let g = locate(m.inner.gene_ids(), &self.id, self.index, "gene")?;
        f(&mut m.edit().genes_mut()[g]);
        Ok(())
    }
}

#[pymethods]
impl PyGene {
    #[getter]
    fn id(&self) -> &str {
        &self.id
    }

    #[getter]
    fn name(&self, py: Python<'_>) -> PyResult<String> {
        self.read(py, |m, g| m.genes()[g].name.clone())
    }

    #[setter]
    fn set_name(&self, py: Python<'_>, name: String) -> PyResult<()> {
        self.write(py, |g| g.name = name)
    }

    /// Cross-references by namespace, e.g. `{"uniprot": ["P0A799"]}`, as in
    /// cobrapy; a copy: assign a dict to change them.
    #[getter]
    fn annotation(&self, py: Python<'_>) -> PyResult<BTreeMap<String, Text>> {
        self.read(py, |m, g| annotation_out(&m.genes()[g].annotation))
    }

    #[setter]
    fn set_annotation(&self, py: Python<'_>, annotation: BTreeMap<String, Text>) -> PyResult<()> {
        self.write(py, |g| g.annotation = annotation_in(annotation))
    }

    /// Free-form notes; a copy: assign a dict to change them.
    #[getter]
    fn notes(&self, py: Python<'_>) -> PyResult<BTreeMap<String, Text>> {
        self.read(py, |m, g| notes_out(&m.genes()[g].notes))
    }

    #[setter]
    fn set_notes(&self, py: Python<'_>, notes: BTreeMap<String, Text>) -> PyResult<()> {
        self.write(py, |g| g.notes = notes_in(notes))
    }

    /// The reactions whose rule names this gene.
    #[getter]
    fn reactions(&self, py: Python<'_>) -> PyResult<Vec<Py<PyAny>>> {
        let rs = self.read(py, |m, g| {
            m.reactions()
                .iter()
                .enumerate()
                .filter(|(_, r)| r.gpr.as_ref().is_some_and(|x| x.genes().contains(&g)))
                .map(|(j, r)| (j, r.id.clone()))
                .collect::<Vec<_>>()
        })?;
        rs.iter().map(|(j, id)| handle(py, &self.model, Kind::Reaction, *j, id)).collect()
    }

    fn __eq__(&self, other: &Bound<'_, PyAny>) -> bool {
        other.cast::<PyGene>().is_ok_and(|o| o.get().id == self.id && o.get().model.is(&self.model))
    }

    fn __hash__(&self) -> u64 {
        use std::hash::{Hash, Hasher};
        let mut h = std::collections::hash_map::DefaultHasher::new();
        self.id.hash(&mut h);
        h.finish()
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        let name = self.name(py)?;
        Ok(if name.is_empty() { format!("<Gene {}>", self.id) } else { format!("<Gene {}: {name}>", self.id) })
    }
}
