//! Flux analyses, called as methods of [`crate::Model`]: [`Model::fba`],
//! [`Model::pfba`], [`Model::fva`], [`Model::deletions`],
//! [`Model::sample`], [`Model::envelope`], [`Model::phase_plane`] and
//! [`Model::minimal_medium`].
//!
//! [`Model::fba`]: crate::Model::fba
//! [`Model::pfba`]: crate::Model::pfba
//! [`Model::fva`]: crate::Model::fva
//! [`Model::deletions`]: crate::Model::deletions
//! [`Model::sample`]: crate::Model::sample
//! [`Model::envelope`]: crate::Model::envelope
//! [`Model::phase_plane`]: crate::Model::phase_plane
//! [`Model::minimal_medium`]: crate::Model::minimal_medium

pub mod deletions;
pub mod envelope;
pub mod fba;
pub mod fva;
pub mod medium;
pub mod moma;
pub mod pfba;
pub mod sampling;

use rayon::prelude::*;

use crate::{Error, FluxProblem, Model, Solver};

/// Runs `f` over `items` in parallel, each thread on its own copy of
/// `problem` so that consecutive solves on a thread warm-start each other.
/// Contiguous chunks keep similar items (e.g. min and max of neighboring
/// reactions) together.
pub(crate) fn par_map<T: Sync, R: Send>(
    problem: &FluxProblem,
    items: &[T],
    f: impl Fn(&mut FluxProblem, &T) -> R + Sync,
) -> Vec<R> {
    let threads = rayon::current_num_threads().max(1);
    let chunk = items.len().div_ceil(threads * 4).max(1);
    items
        .par_chunks(chunk)
        .flat_map_iter(|chunk| {
            let mut p = problem.clone();
            if threads > 1 {
                // the threads already keep the cores busy
                p.set_threads(1);
            }
            chunk.iter().map(|x| f(&mut p, x)).collect::<Vec<_>>()
        })
        .collect()
}

/// The model's problem with `solver`, or the default solver.
pub(crate) fn problem_for(model: &Model, solver: Option<Solver>) -> Result<FluxProblem, Error> {
    match solver {
        Some(s) => FluxProblem::with_solver(model, s),
        None => Ok(FluxProblem::new(model)),
    }
}

/// Objective value as a result: `Ok(None)` for an infeasible LP, so
/// infeasibility (e.g. a lethal deletion) isn't an error.
pub(crate) fn objective_or_infeasible(p: &mut FluxProblem) -> Result<Option<f64>, Error> {
    match p.optimize() {
        Ok(z) => Ok(Some(z)),
        Err(e) if e.is_infeasible() => Ok(None),
        Err(e) => Err(e),
    }
}

/// Adds the row that keeps the problem's objective within `fraction` of its
/// optimum `z`: `>= z - (1 - fraction) |z|` when maximizing, `<= z + (1 -
/// fraction) |z|` when minimizing, relaxed by a small tolerance so that
/// `fraction = 1` stays feasible despite rounding. Returns the row's bounds.
pub(crate) fn keep_optimum(p: &mut FluxProblem, z: f64, fraction: f64) -> Result<(f64, f64), Error> {
    if !(0.0..=1.0).contains(&fraction) {
        return Err(Error::Model(format!("fraction of the optimum {fraction} is not in [0, 1]")));
    }
    let slack = (1.0 - fraction) * z.abs() + 1e-9 * z.abs().max(1.0);
    let objective = p.objective();
    let bounds = if p.maximizing() { (z - slack, f64::INFINITY) } else { (f64::NEG_INFINITY, z + slack) };
    p.add_row(&objective, bounds);
    Ok(bounds)
}
