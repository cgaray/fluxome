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
use crate::{Error, FluxProblem, Model, Solution, Solver};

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
    if solution.fluxes.len() != model.num_reactions() {
        return Err(Error::Model(format!(
            "the solution has {} fluxes, the model {} reactions",
            solution.fluxes.len(),
            model.num_reactions()
        )));
    }
    let mut p = problem_for(model, solver)?;
    let mut sol = cycle_free(&mut p, model, &solution.fluxes, None)?;
    sol.objective = solution.objective;
    Ok(sol)
}

/// CycleFreeFlux of fluxes `v` on `p`, a problem of `model` (its bounds and
/// objective are overwritten, so one problem serves many calls). `also_fixed`
/// keeps one more reaction at its flux, as loopless FVA needs.
pub(crate) fn cycle_free(p: &mut FluxProblem, model: &Model, v: &[f64], also_fixed: Option<usize>) -> Result<Solution, Error> {
    let mut objective = Vec::new();
    let mut fixed = Vec::new();
    for (j, r) in model.reactions.iter().enumerate() {
        let x = v[j];
        if r.is_boundary() || r.objective_coefficient != 0.0 || also_fixed == Some(j) {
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
    match p.solve() {
        // the solution's own rounding can make exactly fixed fluxes
        // infeasible: allow them that rounding
        Err(e) if e.is_infeasible() => {
            // relative to the largest flux: cycles at 1e6 leave mass-balance
            // errors far above 1e-9 of a small exchange flux
            let scale = v.iter().fold(1.0_f64, |m, x| m.max(x.abs()));
            let tol = 1e-9 * scale;
            for j in fixed {
                p.set_column_bounds(j, v[j] - tol, v[j] + tol);
            }
            for (j, r) in model.reactions.iter().enumerate() {
                let (lo, hi) = p.column_bounds(j);
                if !(r.is_boundary() || r.objective_coefficient != 0.0 || also_fixed == Some(j)) {
                    p.set_column_bounds(j, lo - tol * f64::from(lo < 0.0), hi + tol * f64::from(hi > 0.0));
                }
            }
            p.solve()
        }
        r => r,
    }
}

/// Which reactions can be part of an internal cycle: those that can carry
/// flux with every boundary reaction closed (and positive lower bounds,
/// such as maintenance, relaxed to 0). One FVA over the closed network.
pub(crate) fn cyclic_reactions(model: &Model, solver: Option<Solver>) -> Result<Vec<bool>, Error> {
    let mut closed = model.clone();
    for r in &mut closed.reactions {
        r.objective_coefficient = 0.0;
        if r.is_boundary() {
            r.lower_bound = 0.0;
            r.upper_bound = 0.0;
        } else {
            r.lower_bound = r.lower_bound.min(0.0);
            r.upper_bound = r.upper_bound.max(0.0);
        }
    }
    // the model's own constraints may exclude the zero flux; cycles are a
    // property of the network, so drop them here
    closed.remove_constraints(0..model.constraints.len())?;
    let mut fva = closed.fva().fraction(0.0);
    if let Some(s) = solver {
        fva = fva.solver(s);
    }
    let ranges = fva.run()?;
    Ok(ranges.ranges.iter().map(|&(lo, hi)| lo < -1e-9 || hi > 1e-9).collect())
}

/// The model's problem with the loop law as a MILP (Schellenberger et al.
/// 2011): every internal reaction gets a direction indicator `a` and an
/// energy `G = sum_i S_ij mu_i` from free metabolite potentials `mu`, with
/// `G <= -1` when it runs forward (`a = 1`) and `G >= 1` when backward or
/// idle. Potentials make every cycle impossible, since energies around a
/// cycle sum to zero. Potentials replace the usual null-space basis, so
/// none needs computing.
///
/// Only reactions in `cyclic` get the constraints: every cycle lies within
/// the reactions that can carry flux with all exchanges closed, so the loop
/// law on those alone excludes every cycle (as in LLC, Chan et al. 2017).
///
/// `reach` gives each reaction's flux range where it is known (e.g. from
/// FVA): the big-M rows use it instead of the model's bounds, which keeps
/// them exact and tight. Ranges that are infinite fall back to 1e7.
pub(crate) fn loopless_problem(
    model: &Model,
    cyclic: &[bool],
    reach: &[(f64, f64)],
    solver: Option<Solver>,
) -> Result<(FluxProblem, Vec<(usize, usize)>), Error> {
    let mut p = problem_for(model, solver)?;
    let mut indicators = Vec::new();
    let mu: Vec<usize> = (0..model.num_metabolites()).map(|_| p.add_column(.., 0.0).index()).collect();
    let big = |b: f64| b.clamp(-1e7, 1e7);
    for (j, r) in model.reactions.iter().enumerate() {
        if r.is_boundary() || !cyclic[j] {
            continue;
        }
        let a = p.add_column(0.0..=1.0, 0.0).index();
        p.set_integer(a, true);
        indicators.push((j, a));
        let (lb, ub) = (big(reach[j].0.max(r.lower_bound)), big(reach[j].1.min(r.upper_bound)));
        // v <= ub a  and  v >= lb (1 - a)
        p.add_row(&[(j, 1.0), (a, -ub.max(0.0))], ..=0.0);
        p.add_row(&[(j, 1.0), (a, lb.min(0.0))], lb.min(0.0)..);
        // 1 <= G + 1001 a <= 1000
        let mut terms: Vec<(usize, f64)> = r.metabolites.iter().map(|&(i, c)| (mu[i], c)).collect();
        terms.push((a, 1001.0));
        p.add_row(&terms, 1.0..=1000.0);
    }
    Ok((p, indicators))
}
