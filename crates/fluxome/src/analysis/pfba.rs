//! Parsimonious FBA (Lewis et al. 2010): among the flux distributions within
//! `fraction` of the optimal objective, the one with the least total flux
//! `sum |v|`.
//!
//! `|v|` is linearized only where a reaction can run backwards: such a flux is
//! split as `v = p - q` with `p, q >= 0` and `p + q` is minimized; for the
//! others `|v|` is `v` or `-v`.

use crate::analysis::keep_optimum;
use crate::analysis::problem_for;
use crate::{Error, FluxProblem, Model, Solution, Solver};

/// Parsimonious FBA of a model; see [`Model::pfba`].
#[must_use = "call .run() to solve"]
pub struct Pfba<'a> {
    model: &'a Model,
    fraction: f64,
    solver: Option<Solver>,
}

impl Model {
    /// Parsimonious FBA: the optimal flux distribution with the least total
    /// flux. `model.pfba().run()?`; set `.fraction(0.95)` to allow the
    /// objective 5% below its optimum. The solution's `objective` is the
    /// model's objective, and [`Solution::total_flux`] the minimized sum.
    pub fn pfba(&self) -> Pfba<'_> {
        Pfba { model: self, fraction: 1.0, solver: None }
    }
}

impl Pfba<'_> {
    /// Fraction of the optimum to keep, in `[0, 1]` (default 1).
    pub fn fraction(mut self, fraction: f64) -> Self {
        self.fraction = fraction;
        self
    }

    /// Solve with this solver instead of the default.
    pub fn solver(mut self, solver: Solver) -> Self {
        self.solver = Some(solver);
        self
    }

    pub fn run(self) -> Result<Solution, Error> {
        let mut p = problem_for(self.model, self.solver)?;
        let z = p.optimize()?;
        pfba_on(&mut p, z, self.fraction)
    }
}

/// pFBA on an already built and solved problem whose objective has optimum
/// `z`. Adds columns and rows to `p`.
pub fn pfba_on(p: &mut FluxProblem, z: f64, fraction: f64) -> Result<Solution, Error> {
    let objective = p.objective();
    keep_optimum(p, z, fraction)?;
    let n = p.num_reactions();
    let mut total = Vec::with_capacity(n);
    for j in 0..n {
        let (lb, ub) = p.column_bounds(j);
        if lb >= 0.0 {
            total.push((j, 1.0));
        } else if ub <= 0.0 {
            total.push((j, -1.0));
        } else {
            let fwd = p.add_column(0.0.., 0.0);
            let rev = p.add_column(0.0.., 0.0);
            p.add_row(&[(j, 1.0), (fwd.index(), -1.0), (rev.index(), 1.0)], 0.0);
            total.push((fwd.index(), 1.0));
            total.push((rev.index(), 1.0));
        }
    }
    p.set_column_objective(&total, false);
    let mut sol = p.solve()?;
    sol.objective = objective.iter().map(|&(j, c)| c * sol.values[j]).sum();
    Ok(sol)
}

impl Solution {
    /// `sum |v|` over all reactions: what pFBA minimizes.
    pub fn total_flux(&self) -> f64 {
        self.fluxes.iter().map(|v| v.abs()).sum()
    }
}
