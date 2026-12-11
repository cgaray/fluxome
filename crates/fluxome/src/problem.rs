//! The flux-balance LP: optimize `c . v` subject to `S v = 0` and
//! `lb <= v <= ub`, solved with any [`crate::solver`].
//!
//! Analyses solve the same network many times with only bounds or the
//! objective changing, so a [`FluxProblem`] keeps its LP and the last
//! optimal basis, and re-solves from it (a warm start). Adding rows or
//! columns discards the basis: add extra rows (e.g. an objective cutoff)
//! once, then change their bounds.
//!
//! LP columns `0..n` are the model's reactions, in order; rows `0..m` are the
//! mass balances of its metabolites, followed by the model's
//! [`crate::Constraint`]s. Analyses may add further columns and rows through
//! [`FluxProblem::add_column`] and [`FluxProblem::add_row`].

use std::ops::Index;
use std::sync::Arc;

use std::time::Duration;

use feasible::IntoBounds;

use crate::ids::{Ids, Key};
use crate::model::{check_bounds, check_finite};
use crate::solver::{self, LpSolver, Solver};
use crate::{Error, Model};

/// Why a solve didn't give an optimum.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Status {
    Infeasible,
    Unbounded,
    /// A time or iteration limit was hit.
    Stopped,
}

impl std::fmt::Display for Status {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Status::Infeasible => "infeasible",
            Status::Unbounded => "unbounded",
            Status::Stopped => "stopped at a limit",
        })
    }
}

/// The ids a problem's results are named by, shared by all its solutions.
struct Names {
    reactions: Ids,
    metabolites: Ids,
    constraints: Ids,
}

impl std::fmt::Debug for Names {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{} reactions, {} metabolites, {} constraints",
            self.reactions.len(),
            self.metabolites.len(),
            self.constraints.len()
        )
    }
}

/// An optimal flux distribution. Index it by reaction id or index:
/// `sol["PGK"]`, `sol[3]`.
#[derive(Debug, Clone)]
pub struct Solution {
    /// The objective value, in the problem's own sense.
    pub objective: f64,
    /// Fluxes by reaction, in model order.
    pub fluxes: Vec<f64>,
    /// Values of all LP columns: the fluxes, then any added columns.
    pub values: Vec<f64>,
    /// Simplex iterations used.
    pub iterations: u64,
    /// Whether this is a proven optimum. Only a MILP stopped at its time
    /// limit with [`FluxProblem::keep_incumbent`] gives `false`: the best
    /// solution found by then.
    pub optimal: bool,
    shadow_prices: Option<Vec<f64>>,
    constraint_duals: Option<Vec<f64>>,
    reduced_costs: Option<Vec<f64>>,
    names: Arc<Names>,
}

fn dual(values: &Option<Vec<f64>>, i: usize) -> Result<f64, Error> {
    values.as_ref().map(|v| v[i]).ok_or_else(|| Error::Solver("no duals for this solve".into()))
}

impl Solution {
    /// A reaction's flux.
    pub fn flux(&self, reaction: impl Key) -> Result<f64, Error> {
        Ok(self.fluxes[self.names.reactions.require(reaction)?])
    }

    /// `(reaction id, flux)` for every reaction, in model order.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = (&str, f64)> {
        self.names.reactions.iter().zip(self.fluxes.iter().copied())
    }

    /// Like [`Solution::iter`], only the reactions whose flux exceeds `1e-9`
    /// in magnitude.
    pub fn active(&self) -> impl Iterator<Item = (&str, f64)> {
        self.iter().filter(|(_, v)| v.abs() > 1e-9)
    }

    /// The dual of a metabolite's mass balance: the change in the objective
    /// per unit of the metabolite supplied.
    pub fn shadow_price(&self, metabolite: impl Key) -> Result<f64, Error> {
        dual(&self.shadow_prices, self.names.metabolites.require(metabolite)?)
    }

    /// The dual of one of the model's [`crate::Constraint`]s.
    pub fn dual(&self, constraint: impl Key) -> Result<f64, Error> {
        dual(&self.constraint_duals, self.names.constraints.require(constraint)?)
    }

    pub fn reduced_cost(&self, reaction: impl Key) -> Result<f64, Error> {
        dual(&self.reduced_costs, self.names.reactions.require(reaction)?)
    }

    /// Shadow prices by metabolite, in model order.
    pub fn shadow_prices(&self) -> Option<&[f64]> {
        self.shadow_prices.as_deref()
    }

    pub fn reaction_ids(&self) -> &Ids {
        &self.names.reactions
    }
}

impl Index<usize> for Solution {
    type Output = f64;

    fn index(&self, j: usize) -> &f64 {
        &self.fluxes[j]
    }
}

impl Index<&str> for Solution {
    type Output = f64;

    /// # Panics
    ///
    /// If the solution has no reaction `id`; [`Solution::flux`] returns an
    /// error instead.
    fn index(&self, id: &str) -> &f64 {
        match self.names.reactions.require(id) {
            Ok(j) => &self.fluxes[j],
            Err(e) => panic!("{e}"),
        }
    }
}

/// An added LP row, for [`FluxProblem::set_row_bounds`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Row(usize);

impl Row {
    pub fn index(self) -> usize {
        self.0
    }
}

/// An added LP column; its value is `solution.values[col.index()]`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Column(usize);

impl Column {
    pub fn index(self) -> usize {
        self.0
    }
}

/// The LP of a model, kept between solves; see the module documentation.
#[derive(Debug, Clone)]
pub struct FluxProblem {
    lp: Box<dyn LpSolver>,
    names: Arc<Names>,
    num_metabolites: usize,
}

impl FluxProblem {
    /// Builds the LP of `model`, with its bounds, constraints and objective,
    /// for the [default solver](crate::solver::default_solver).
    ///
    /// # Panics
    ///
    /// If the model holds a number the LP can't, which only setting its
    /// public fields directly can cause: a NaN, a lower bound above its
    /// upper bound or at +inf, or an infinite coefficient. The analyses
    /// ([`Model::fba`] and the rest) return these as an error instead.
    pub fn new(model: &Model) -> FluxProblem {
        let lp = solver::default_solver().backend().expect("the default solver is available");
        FluxProblem::with_backend(model, lp)
    }

    /// Like [`FluxProblem::new`], with the given solver; an error if this
    /// build of fluxome doesn't include it.
    pub fn with_solver(model: &Model, solver: Solver) -> Result<FluxProblem, Error> {
        check_lp(model)?;
        Ok(FluxProblem::with_backend(model, solver.backend()?))
    }

    /// Builds the LP of `model` in `lp`, an empty LP of any
    /// [`LpSolver`] backend.
    ///
    /// # Panics
    ///
    /// If `lp` isn't empty, or the model holds a number the LP can't (see
    /// [`FluxProblem::new`]).
    pub fn with_backend(model: &Model, mut lp: Box<dyn LpSolver>) -> FluxProblem {
        assert!(lp.num_columns() == 0 && lp.num_rows() == 0, "FluxProblem::with_backend needs an empty LP");
        if let Err(e) = check_lp(model) {
            panic!("{e}");
        }
        for r in &model.reactions {
            lp.add_column(r.lower_bound, r.upper_bound, 0.0);
        }
        let rows = model.stoichiometry_rows();
        for row in &rows {
            lp.add_row(row, 0.0, 0.0);
        }
        for c in &model.constraints {
            lp.add_row(&c.reactions, c.lower_bound, c.upper_bound);
        }
        let objective: Vec<(usize, f64)> = model
            .reactions
            .iter()
            .enumerate()
            .filter(|(_, r)| r.objective_coefficient != 0.0)
            .map(|(j, r)| (j, r.objective_coefficient))
            .collect();
        lp.set_objective(&objective, model.maximize);
        let names = Names {
            reactions: model.reaction_ids().clone(),
            metabolites: model.metabolite_ids().clone(),
            constraints: model.constraint_ids().clone(),
        };
        FluxProblem { lp, names: Arc::new(names), num_metabolites: rows.len() }
    }

    pub fn num_reactions(&self) -> usize {
        self.names.reactions.len()
    }

    pub fn reaction_ids(&self) -> &Ids {
        &self.names.reactions
    }

    /// The LP backend.
    pub fn backend(&self) -> &dyn LpSolver {
        &*self.lp
    }

    /// The LP backend as its concrete type, for solver-specific settings;
    /// `None` if the problem uses another solver.
    pub fn backend_mut<T: LpSolver + 'static>(&mut self) -> Option<&mut T> {
        self.lp.as_any_mut().downcast_mut::<T>()
    }

    /// Threads one solve may use; 0 (the default) lets the solver decide.
    pub fn set_threads(&mut self, threads: usize) {
        self.lp.set_threads(threads);
    }

    /// Stops each solve after `limit`, with [`Status::Stopped`].
    pub fn set_time_limit(&mut self, limit: impl Into<Option<Duration>>) {
        self.lp.set_time_limit(limit.into());
    }

    /// With a time limit, lets a MILP stopped at the limit return its best
    /// solution (with [`Solution::optimal`] false) instead of an error.
    pub fn keep_incumbent(&mut self, keep: bool) {
        self.lp.set_keep_incumbent(keep);
    }

    /// A known solution, as `(column, value)` pairs, to start the next MILP
    /// search from: at least the integer columns. Empty clears it.
    pub fn set_mip_start(&mut self, start: &[(usize, f64)]) {
        self.lp.set_mip_start(start);
    }

    /// Forgets the warm-start basis, so the next solve starts cold.
    pub fn clear_basis(&mut self) {
        self.lp.clear_basis();
    }

    /// A reaction's flux bounds.
    pub fn bounds(&self, reaction: impl Key) -> Result<(f64, f64), Error> {
        Ok(self.lp.column_bounds(self.names.reactions.require(reaction)?))
    }

    /// Sets a reaction's flux bounds: `-10.0..=1000.0`, `..=5.0`, `0.0`, ...
    pub fn set_bounds(&mut self, reaction: impl Key, bounds: impl IntoBounds) -> Result<(), Error> {
        let j = self.names.reactions.require(reaction)?;
        let (lower, upper) = bounds.into_bounds();
        check_bounds("reaction", self.names.reactions.id(j), lower, upper)?;
        self.set_column_bounds(j, lower, upper);
        Ok(())
    }

    pub(crate) fn column_bounds(&self, j: usize) -> (f64, f64) {
        self.lp.column_bounds(j)
    }

    pub(crate) fn set_column_bounds(&mut self, j: usize, lower: f64, upper: f64) {
        self.lp.set_column_bounds(j, lower, upper);
    }

    /// Sets the objective to `(reaction, coefficient)` terms.
    pub fn set_objective<K: Key>(&mut self, terms: impl IntoIterator<Item = (K, f64)>, maximize: bool) -> Result<(), Error> {
        let terms: Vec<(usize, f64)> = terms
            .into_iter()
            .map(|(r, c)| {
                let j = self.names.reactions.require(r)?;
                check_finite("reaction", self.names.reactions.id(j), "objective coefficient", c)?;
                Ok((j, c))
            })
            .collect::<Result<_, Error>>()?;
        crate::model::check_once(&terms, |j| self.names.reactions.id(j).to_string())?;
        self.set_column_objective(&terms, maximize);
        Ok(())
    }

    /// Makes the objective to maximize one reaction's flux.
    pub fn maximize(&mut self, reaction: impl Key) -> Result<(), Error> {
        self.set_objective([(reaction, 1.0)], true)
    }

    /// Makes the objective to minimize one reaction's flux.
    pub fn minimize(&mut self, reaction: impl Key) -> Result<(), Error> {
        self.set_objective([(reaction, 1.0)], false)
    }

    /// Sets the objective over LP columns (reactions and added columns).
    pub fn set_column_objective(&mut self, terms: &[(usize, f64)], maximize: bool) {
        self.lp.set_objective(terms, maximize);
    }

    /// The current objective as `(column, coefficient)`, nonzeros only.
    pub fn objective(&self) -> Vec<(usize, f64)> {
        self.lp.objective()
    }

    pub fn maximizing(&self) -> bool {
        self.lp.maximizing()
    }

    /// Adds a column with `bounds` and an objective coefficient. Discards
    /// the warm-start basis.
    pub fn add_column(&mut self, bounds: impl IntoBounds, objective: f64) -> Column {
        let (lower, upper) = bounds.into_bounds();
        Column(self.lp.add_column(lower, upper, objective))
    }

    /// Adds the row `bounds ∋ sum c * x[column]`. Discards the warm-start
    /// basis.
    pub fn add_row(&mut self, terms: &[(usize, f64)], bounds: impl IntoBounds) -> Row {
        let (lower, upper) = bounds.into_bounds();
        Row(self.lp.add_row(terms, lower, upper))
    }

    /// Makes an LP column (a reaction or an added column) integer, turning
    /// the problem into a MILP, or continuous again.
    pub fn set_integer(&mut self, column: usize, integer: bool) {
        self.lp.set_integer(column, integer);
    }

    pub fn set_row_bounds(&mut self, row: Row, bounds: impl IntoBounds) {
        let (lower, upper) = bounds.into_bounds();
        self.lp.set_row_bounds(row.0, lower, upper);
    }

    /// Solves, starting from the last optimal basis if there is one.
    pub fn solve(&mut self) -> Result<Solution, Error> {
        let sol = self.lp.solve()?;
        let n = self.num_reactions();
        let (m, k) = (self.num_metabolites, self.names.constraints.len());
        Ok(Solution {
            objective: sol.objective,
            fluxes: sol.values[..n].to_vec(),
            shadow_prices: sol.row_duals.as_ref().map(|y| y[..m].to_vec()),
            constraint_duals: sol.row_duals.as_ref().map(|y| y[m..m + k].to_vec()),
            reduced_costs: sol.reduced_costs.map(|d| d[..n].to_vec()),
            iterations: sol.iterations,
            optimal: sol.optimal,
            values: sol.values,
            names: self.names.clone(),
        })
    }

    /// Solves and returns only the objective value.
    pub fn optimize(&mut self) -> Result<f64, Error> {
        self.solve().map(|s| s.objective)
    }
}

/// That every number `model`'s LP is built from is one the LP can hold:
/// bounds that are numbers with lower ≤ upper, lower never +inf and upper
/// never -inf, finite coefficients, and indices in range. The readers and
/// `add_*` methods already check this, but a model's fields are public and
/// can be set to anything; this turns the solver's panic into an error.
pub(crate) fn check_lp(model: &Model) -> Result<(), Error> {
    let (n, m) = (model.reactions.len(), model.metabolites.len());
    for r in &model.reactions {
        check_bounds("reaction", &r.id, r.lower_bound, r.upper_bound)?;
        check_finite("reaction", &r.id, "objective coefficient", r.objective_coefficient)?;
        for &(i, c) in &r.metabolites {
            check_finite("reaction", &r.id, "stoichiometric coefficient", c)?;
            if i >= m {
                return Err(Error::Model(format!("reaction {:?} refers to metabolite index {i}, model has {m}", r.id)));
            }
        }
    }
    for c in &model.constraints {
        check_bounds("constraint", &c.id, c.lower_bound, c.upper_bound)?;
        for &(j, a) in &c.reactions {
            check_finite("constraint", &c.id, "coefficient", a)?;
            if j >= n {
                return Err(Error::Model(format!("constraint {:?} refers to reaction index {j}, model has {n}", c.id)));
            }
        }
    }
    Ok(())
}
