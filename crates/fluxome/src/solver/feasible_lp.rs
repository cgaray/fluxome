//! The feasible backend.

use std::any::Any;
use std::time::Duration;

use feasible::{Basis, Constr, LinExpr, Options, Outcome, Sense, Var};

use super::{LpSolution, LpSolver, not_optimal};
use crate::Error;
use crate::problem::Status;

/// An LP solved with feasible. Its solver options are available through
/// [`FeasibleLp::options_mut`]:
///
/// ```
/// # let model = fluxome::Model::default();
/// let mut p = model.problem();
/// if let Some(lp) = p.backend_mut::<fluxome::solver::FeasibleLp>() {
///     lp.options_mut().primal_tol = 1e-9;
/// }
/// ```
#[derive(Debug, Clone)]
pub struct FeasibleLp {
    lp: feasible::Model,
    basis: Option<Basis>,
    options: Options,
    keep_incumbent: bool,
}

impl Default for FeasibleLp {
    fn default() -> Self {
        Self::new()
    }
}

impl FeasibleLp {
    pub fn new() -> FeasibleLp {
        FeasibleLp { lp: feasible::Model::new(Sense::Maximize), basis: None, options: Options::default(), keep_incumbent: false }
    }

    /// feasible's solver options; `warm_start` is managed by the backend.
    pub fn options_mut(&mut self) -> &mut Options {
        &mut self.options
    }

    /// The feasible model, e.g. to write it as MPS.
    pub fn model(&self) -> &feasible::Model {
        &self.lp
    }
}

fn expr(terms: &[(usize, f64)]) -> LinExpr {
    let mut e = LinExpr::new();
    for &(j, c) in terms {
        e.add_term(Var::from_index(j), c);
    }
    e
}

impl LpSolver for FeasibleLp {
    fn name(&self) -> &'static str {
        "feasible"
    }

    fn boxed_clone(&self) -> Box<dyn LpSolver> {
        Box::new(self.clone())
    }

    fn num_columns(&self) -> usize {
        self.lp.num_vars()
    }

    fn num_rows(&self) -> usize {
        self.lp.num_constrs()
    }

    fn add_column(&mut self, lower: f64, upper: f64, objective: f64) -> usize {
        self.basis = None;
        self.lp.add_var((lower, upper), objective).index()
    }

    fn add_row(&mut self, terms: &[(usize, f64)], lower: f64, upper: f64) -> usize {
        self.basis = None;
        self.lp.add_constr(expr(terms), (lower, upper)).index()
    }

    fn column_bounds(&self, column: usize) -> (f64, f64) {
        self.lp.bounds(Var::from_index(column))
    }

    fn set_column_bounds(&mut self, column: usize, lower: f64, upper: f64) {
        self.lp.set_bounds(Var::from_index(column), (lower, upper));
    }

    fn set_row_bounds(&mut self, row: usize, lower: f64, upper: f64) {
        self.lp.set_constr_bounds(Constr::from_index(row), (lower, upper));
    }

    fn set_objective(&mut self, terms: &[(usize, f64)], maximize: bool) {
        self.lp.set_objective(expr(terms));
        self.lp.set_sense(if maximize { Sense::Maximize } else { Sense::Minimize });
    }

    fn objective(&self) -> Vec<(usize, f64)> {
        self.lp.vars().map(|v| (v.index(), self.lp.obj(v))).filter(|(_, c)| *c != 0.0).collect()
    }

    fn maximizing(&self) -> bool {
        self.lp.sense() == Sense::Maximize
    }

    fn set_integer(&mut self, column: usize, integer: bool) {
        self.lp.set_integer(Var::from_index(column), integer);
    }

    fn solve(&mut self) -> Result<LpSolution, Error> {
        let mut warm = self.options.clone();
        if !self.lp.has_integers() {
            warm.warm_start = self.basis.clone();
        }
        let outcome = match self.lp.solve(&warm) {
            // a numerical failure from a warm start is retried cold
            Err(_) if warm.warm_start.is_some() => self.lp.solve(&self.options),
            r => r,
        };
        // and a cold one with other perturbations of the simplex path
        let outcome = match outcome {
            Err(_) => {
                let mut other = self.options.clone();
                other.seed = other.seed.wrapping_add(0x9e37_79b9);
                self.lp.solve(&other)
            }
            r => r,
        }
        .map_err(|e| Error::Solver(e.to_string()))?;
        let (sol, optimal) = match outcome {
            Outcome::Optimal(sol) => (sol, true),
            Outcome::Infeasible => return Err(not_optimal(Status::Infeasible)),
            Outcome::Unbounded => return Err(not_optimal(Status::Unbounded)),
            Outcome::Stopped { best: Some(sol), .. } if self.keep_incumbent && self.lp.has_integers() => (sol, false),
            Outcome::Stopped { .. } => return Err(not_optimal(Status::Stopped)),
        };
        let mip = self.lp.has_integers();
        if let Some(b) = sol.basis().filter(|_| !mip) {
            self.basis = Some(b.clone());
        }
        Ok(LpSolution {
            objective: sol.objective(),
            values: sol.values().to_vec(),
            row_duals: if mip { None } else { self.lp.constrs().map(|c| sol.dual(c)).collect() },
            reduced_costs: if mip { None } else { self.lp.vars().map(|v| sol.reduced_cost(v)).collect() },
            iterations: sol.stats().iterations,
            optimal,
        })
    }

    fn clear_basis(&mut self) {
        self.basis = None;
    }

    fn set_threads(&mut self, threads: usize) {
        self.options.threads = threads;
        if threads == 1 {
            self.options.concurrent = false;
        }
    }

    fn set_time_limit(&mut self, limit: Option<Duration>) {
        self.options.time_limit = limit;
    }

    fn set_keep_incumbent(&mut self, keep: bool) {
        self.keep_incumbent = keep;
    }

    fn set_mip_start(&mut self, start: &[(usize, f64)]) {
        // feasible takes a full vector, fixes its integer values and solves
        // the LP for the rest, so the continuous values given don't matter
        self.options.mip_start = (!start.is_empty()).then(|| {
            let mut values = vec![0.0; self.lp.num_vars()];
            for &(j, v) in start {
                values[j] = v;
            }
            values
        });
    }

    fn as_any_mut(&mut self) -> &mut dyn Any {
        self
    }
}
