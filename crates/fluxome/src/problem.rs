//! The flux-balance LP: optimize `c . v` subject to `S v = 0` and
//! `lb <= v <= ub`, solved with feasible.
//!
//! Analyses solve the same network many times with only bounds or the
//! objective changing, so a [`FluxProblem`] keeps its feasible model and the
//! last optimal basis, and re-solves from it (a warm start). feasible only
//! accepts a basis of the same shape, so adding rows or columns discards it:
//! add extra rows (e.g. an objective cutoff) once, then change their bounds.
//!
//! LP columns `0..n` are the model's reactions, in order; rows `0..m` are the
//! mass balances of its metabolites, followed by the model's
//! [`crate::Constraint`]s. Analyses may add further columns and rows through
//! [`FluxProblem::add_column`] and [`FluxProblem::add_row`].

use std::ops::Index;
use std::sync::Arc;

use feasible::{Basis, Constr, IntoBounds, LinExpr, Options, Outcome, Sense, Var};

use crate::ids::{Ids, Key};
use crate::model::check_bounds;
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
pub struct Row(Constr);

/// An added LP column; its value is `solution.values[col.index()]`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Column(Var);

impl Column {
    pub fn index(self) -> usize {
        self.0.index()
    }
}

/// The LP of a model, kept between solves; see the module documentation.
#[derive(Debug, Clone)]
pub struct FluxProblem {
    lp: feasible::Model,
    names: Arc<Names>,
    mass_balance: Vec<Constr>,
    constraints: Vec<Constr>,
    basis: Option<Basis>,
    options: Options,
}

fn sense(maximize: bool) -> Sense {
    if maximize { Sense::Maximize } else { Sense::Minimize }
}

impl FluxProblem {
    /// Builds the LP of `model`, with its bounds, constraints and objective.
    pub fn new(model: &Model) -> FluxProblem {
        let mut lp = feasible::Model::new(sense(model.maximize));
        let vars: Vec<Var> =
            model.reactions.iter().map(|r| lp.add_var((r.lower_bound, r.upper_bound), r.objective_coefficient)).collect();
        let expr = |terms: &[(usize, f64)]| {
            let mut e = LinExpr::new();
            for &(j, c) in terms {
                e.add_term(vars[j], c);
            }
            e
        };
        let mass_balance = model.stoichiometry_rows().iter().map(|row| lp.add_constr(expr(row), 0.0)).collect();
        let constraints =
            model.constraints.iter().map(|c| lp.add_constr(expr(&c.reactions), (c.lower_bound, c.upper_bound))).collect();
        let names = Names {
            reactions: model.reaction_ids().clone(),
            metabolites: model.metabolite_ids().clone(),
            constraints: model.constraint_ids().clone(),
        };
        FluxProblem { lp, names: Arc::new(names), mass_balance, constraints, basis: None, options: Options::default() }
    }

    pub fn num_reactions(&self) -> usize {
        self.names.reactions.len()
    }

    pub fn reaction_ids(&self) -> &Ids {
        &self.names.reactions
    }

    /// Solver options used by [`FluxProblem::solve`]; `warm_start` is managed
    /// by the problem and overridden.
    pub fn options_mut(&mut self) -> &mut Options {
        &mut self.options
    }

    /// Forgets the warm-start basis, so the next solve starts cold.
    pub fn clear_basis(&mut self) {
        self.basis = None;
    }

    /// The underlying feasible model.
    pub fn lp(&self) -> &feasible::Model {
        &self.lp
    }

    /// A reaction's flux bounds.
    pub fn bounds(&self, reaction: impl Key) -> Result<(f64, f64), Error> {
        Ok(self.lp.bounds(Var::from_index(self.names.reactions.require(reaction)?)))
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
        self.lp.bounds(Var::from_index(j))
    }

    pub(crate) fn set_column_bounds(&mut self, j: usize, lower: f64, upper: f64) {
        self.lp.set_bounds(Var::from_index(j), (lower, upper));
    }

    /// Sets the objective to `(reaction, coefficient)` terms.
    pub fn set_objective<K: Key>(&mut self, terms: impl IntoIterator<Item = (K, f64)>, maximize: bool) -> Result<(), Error> {
        let terms: Vec<(usize, f64)> =
            terms.into_iter().map(|(r, c)| Ok((self.names.reactions.require(r)?, c))).collect::<Result<_, Error>>()?;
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
        let mut e = LinExpr::new();
        for &(j, c) in terms {
            e.add_term(Var::from_index(j), c);
        }
        self.lp.set_objective(e);
        self.lp.set_sense(sense(maximize));
    }

    /// The current objective as `(column, coefficient)`, nonzeros only.
    pub fn objective(&self) -> Vec<(usize, f64)> {
        self.lp.vars().map(|v| (v.index(), self.lp.obj(v))).filter(|(_, c)| *c != 0.0).collect()
    }

    pub fn maximizing(&self) -> bool {
        self.lp.sense() == Sense::Maximize
    }

    /// Adds a column with `bounds` and an objective coefficient. Discards
    /// the warm-start basis.
    pub fn add_column(&mut self, bounds: impl IntoBounds, objective: f64) -> Column {
        self.basis = None;
        Column(self.lp.add_var(bounds, objective))
    }

    /// Adds the row `bounds ∋ sum c * x[column]`. Discards the warm-start
    /// basis.
    pub fn add_row(&mut self, terms: &[(usize, f64)], bounds: impl IntoBounds) -> Row {
        self.basis = None;
        let mut e = LinExpr::new();
        for &(j, c) in terms {
            e.add_term(Var::from_index(j), c);
        }
        Row(self.lp.add_constr(e, bounds))
    }

    pub fn set_row_bounds(&mut self, row: Row, bounds: impl IntoBounds) {
        self.lp.set_constr_bounds(row.0, bounds);
    }

    /// Solves from the last optimal basis if there is one. A numerical
    /// failure from a warm start is retried cold.
    pub fn solve(&mut self) -> Result<Solution, Error> {
        let mut warm = self.options.clone();
        warm.warm_start = self.basis.clone();
        let outcome = match self.lp.solve(&warm) {
            Err(_) if warm.warm_start.is_some() => self.lp.solve(&self.options),
            r => r,
        }
        .map_err(|e| Error::Solver(e.to_string()))?;
        let sol = match outcome {
            Outcome::Optimal(sol) => sol,
            Outcome::Infeasible => return Err(Error::NotOptimal(Status::Infeasible)),
            Outcome::Unbounded => return Err(Error::NotOptimal(Status::Unbounded)),
            Outcome::Stopped { .. } => return Err(Error::NotOptimal(Status::Stopped)),
        };
        if let Some(b) = sol.basis() {
            self.basis = Some(b.clone());
        }
        let n = self.num_reactions();
        let values = sol.values().to_vec();
        let duals = |rows: &[Constr]| rows.iter().map(|&c| sol.dual(c)).collect::<Option<Vec<f64>>>();
        Ok(Solution {
            objective: sol.objective(),
            fluxes: values[..n].to_vec(),
            shadow_prices: duals(&self.mass_balance),
            constraint_duals: duals(&self.constraints),
            reduced_costs: (0..n).map(|j| sol.reduced_cost(Var::from_index(j))).collect(),
            iterations: sol.stats().iterations,
            values,
            names: self.names.clone(),
        })
    }

    /// Solves and returns only the objective value.
    pub fn optimize(&mut self) -> Result<f64, Error> {
        self.solve().map(|s| s.objective)
    }
}
