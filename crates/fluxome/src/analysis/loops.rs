//! Loop removal with CycleFreeFlux (Desouki et al. 2015).
//!
//! FBA solutions often contain internal cycles: reactions running in a
//! circle at high flux, which thermodynamics forbids and which change
//! nothing outside the cycle. CycleFreeFlux removes them with one LP:
//! - boundary and objective reactions keep their fluxes;
//! - each internal flux keeps its direction and can only shrink;
//! - the total internal flux `sum |v_j|` is minimized.
//!
//! Every flux distribution has a loopless one with the same exchanges,
//! so the result has the same exchanges and objective value.

use crate::analysis::problem_for;
use crate::{Error, Model, Solution, Solver};

impl Model {
    /// The fluxes of `solution` without internal cycles: same exchange
    /// and objective fluxes, every internal flux in the same direction and
    /// no larger. See the [module docs](crate::analysis::loops).
    pub fn remove_loops(&self, solution: &Solution) -> Result<Solution, Error> {
        remove_loops_with(self, solution, None)
    }
}

/// [`Model::remove_loops`] with a given solver.
pub fn remove_loops_with(model: &Model, solution: &Solution, solver: Option<Solver>) -> Result<Solution, Error> {
    let v = &solution.fluxes;
    if v.len() != model.num_reactions() {
        return Err(Error::Model(format!("the solution has {} fluxes, the model {} reactions", v.len(), model.num_reactions())));
    }
    let mut p = problem_for(model, solver)?;
    let mut objective = Vec::new();
    let mut fixed = Vec::new();
    for (j, r) in model.reactions.iter().enumerate() {
        let x = v[j];
        if r.is_boundary() || r.objective_coefficient != 0.0 {
            p.set_column_bounds(j, x, x);
            fixed.push(j);
        } else if x >= 0.0 {
            // toward 0, but not past a positive lower bound (e.g. maintenance)
            p.set_column_bounds(j, r.lower_bound.max(0.0).min(x), x);
            objective.push((j, 1.0));
        } else {
            p.set_column_bounds(j, x, r.upper_bound.min(0.0).max(x));
            objective.push((j, -1.0));
        }
    }
    p.set_column_objective(&objective, false);
    let mut sol = match p.solve() {
        // the solution's own rounding can make exactly fixed fluxes
        // infeasible: allow them that rounding
        Err(e) if e.is_infeasible() => {
            for j in fixed {
                let tol = 1e-9 * v[j].abs().max(1.0);
                p.set_column_bounds(j, v[j] - tol, v[j] + tol);
            }
            p.solve()?
        }
        r => r?,
    };
    sol.objective = solution.objective;
    Ok(sol)
}
