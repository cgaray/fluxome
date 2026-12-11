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
pub mod dfba;
pub mod envelope;
pub mod fastcore;
pub mod fba;
pub mod fva;
pub mod gapfill;
pub mod geometric;
pub mod loops;
pub mod medium;
pub mod moma;
pub mod optknock;
pub mod pfba;
pub mod sampling;
pub mod summary;

use rayon::prelude::*;

use crate::{Error, FluxProblem, Model, Row, Solution, Solver};

/// Runs `f` over `items` in parallel, each thread on its own copy of
/// `problem` so that consecutive solves on a thread warm-start each other.
/// Contiguous chunks keep similar items (e.g. min and max of neighboring
/// reactions) together.
pub(crate) fn par_map<T: Sync, R: Send>(
    problem: &FluxProblem,
    items: &[T],
    f: impl Fn(&mut FluxProblem, &T) -> R + Sync,
) -> Vec<R> {
    par_map_with(|| problem.clone(), items, |p, x| f(p, x))
}

/// Like [`par_map`], with per-chunk state from `init` (e.g. several
/// problems); every [`FluxProblem`] in it should be set to one thread.
pub(crate) fn par_map_with<S: Threaded, T: Sync, R: Send>(
    init: impl Fn() -> S + Sync,
    items: &[T],
    f: impl Fn(&mut S, &T) -> R + Sync,
) -> Vec<R> {
    let threads = rayon::current_num_threads().max(1);
    let chunk = items.len().div_ceil(threads * 4).max(1);
    let stage = crate::progress::stage(items.len());
    items
        .par_chunks(chunk)
        .flat_map_iter(|chunk| {
            let mut state = init();
            if threads > 1 {
                // the threads already keep the cores busy
                state.single_threaded();
            }
            chunk
                .iter()
                .map(|x| {
                    let r = f(&mut state, x);
                    stage.step();
                    r
                })
                .collect::<Vec<_>>()
        })
        .collect()
}

/// State of a [`par_map_with`] worker.
pub(crate) trait Threaded {
    fn single_threaded(&mut self);
}

impl Threaded for FluxProblem {
    fn single_threaded(&mut self) {
        self.set_threads(1);
    }
}

impl<A: Threaded, B: Threaded> Threaded for (A, B) {
    fn single_threaded(&mut self) {
        self.0.single_threaded();
        self.1.single_threaded();
    }
}

/// The model's problem with `solver`, or the default solver.
pub(crate) fn problem_for(model: &Model, solver: Option<Solver>) -> Result<FluxProblem, Error> {
    match solver {
        Some(s) => FluxProblem::with_solver(model, s),
        None => {
            crate::problem::check_lp(model)?;
            Ok(FluxProblem::new(model))
        }
    }
}

/// Adds the row that keeps the problem's objective within `fraction` of its
/// optimum `z`: `>= z - (1 - fraction) |z|` when maximizing, `<= z + (1 -
/// fraction) |z|` when minimizing. At `fraction = 1` that is `z` itself,
/// with no slack: a slack, however small, is objective that a secondary
/// objective can trade, and pFBA spends 1e-9 of it on a whole extra route
/// carrying ~1e-7 (#51). Solve through [`Kept::solve`], which loosens the
/// row by a rounding tolerance only if the exact bound comes back infeasible.
pub(crate) fn keep_optimum(p: &mut FluxProblem, z: f64, fraction: f64) -> Result<Kept, Error> {
    if !(0.0..=1.0).contains(&fraction) {
        return Err(Error::Model(format!("fraction of the optimum {fraction} is not in [0, 1]")));
    }
    let slack = (1.0 - fraction) * z.abs();
    let objective = p.objective();
    let bounds = if p.maximizing() { (z - slack, f64::INFINITY) } else { (f64::NEG_INFINITY, z + slack) };
    let row = p.add_row(&objective, bounds);
    Ok(Kept { row, z, bounds })
}

/// The row [`keep_optimum`] added.
pub(crate) struct Kept {
    row: Row,
    z: f64,
    /// The row's bounds, after any loosening.
    pub(crate) bounds: (f64, f64),
}

impl Kept {
    /// Loosens the row by `1e-9 |z|` (at least 1e-9), for rounding.
    pub(crate) fn relax(&mut self, p: &mut FluxProblem) {
        let tolerance = 1e-9 * self.z.abs().max(1.0);
        self.bounds = (self.bounds.0 - tolerance, self.bounds.1 + tolerance);
        p.set_row_bounds(self.row, self.bounds);
    }

    /// Solves `p`; if that is infeasible, which a bound at the optimum the
    /// solver just returned can be only by rounding, loosens the row and
    /// solves again. Feasibility doesn't depend on the objective, so later
    /// solves of `p` with other objectives need no fallback.
    pub(crate) fn solve(&mut self, p: &mut FluxProblem) -> Result<Solution, Error> {
        match p.solve() {
            Err(e) if e.is_infeasible() => {
                self.relax(p);
                p.solve()
            }
            r => r,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn keep_optimum_is_exact_and_falls_back() {
        let mut m = Model::new("t");
        m.reaction("in", "-> a").unwrap().upper(3.0);
        m.reaction("out", "a ->").unwrap();
        m.maximize("out").unwrap();
        let mut p = FluxProblem::new(&m);
        let z = p.optimize().unwrap();
        assert_eq!(keep_optimum(&mut p, z, 1.0).unwrap().bounds, (3.0, f64::INFINITY));
        assert_eq!(keep_optimum(&mut p, z, 0.5).unwrap().bounds, (1.5, f64::INFINITY));

        // loosening, by 1e-9 |z|
        let mut kept = keep_optimum(&mut p, z, 1.0).unwrap();
        kept.relax(&mut p);
        assert_eq!(kept.bounds, (3.0 - 3e-9, f64::INFINITY));

        // a bound beyond the solver's tolerance and the loosening: still
        // infeasible after the fallback
        let mut p = FluxProblem::new(&m);
        let mut kept = keep_optimum(&mut p, 3.1, 1.0).unwrap();
        assert!(kept.solve(&mut p).unwrap_err().is_infeasible());
        assert!(kept.bounds.0 < 3.1);
    }
}
