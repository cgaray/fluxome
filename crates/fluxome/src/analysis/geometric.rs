//! Geometric FBA (Smallbone & Simeonidis 2009): a unique optimal flux
//! distribution at the center of the optimal face.
//!
//! FBA's optimal fluxes are rarely unique. Geometric FBA picks one with a
//! definite rule, so it doesn't depend on the solver's path:
//! 1. Fix the objective at its optimum and take each flux's FVA range.
//! 2. Minimize the total distance `sum |v - c|` to the ranges' centers `c`.
//! 3. Keep that distance, and repeat on the smaller set of solutions until
//!    every range is narrower than a tolerance.
//!
//! The answer is the last minimum-distance solution. Once the ranges stop
//! shrinking, it is within about 1e-5 of their center, the limit set by
//! solver tolerances.

use crate::analysis::{keep_optimum, par_map, problem_for};
use crate::{Error, Model, Row, Solution, Solver};

/// Geometric FBA of a model; see [`Model::geometric_fba`].
#[must_use = "call .run() to solve"]
pub struct GeometricFba<'a> {
    model: &'a Model,
    tolerance: f64,
    max_rounds: usize,
    solver: Option<Solver>,
}

impl Model {
    /// Geometric FBA: the optimal flux distribution at the center of the
    /// optimal face; unique, unlike [`Model::fba`]'s. See the
    /// [module docs](crate::analysis::geometric).
    pub fn geometric_fba(&self) -> GeometricFba<'_> {
        GeometricFba { model: self, tolerance: 1e-6, max_rounds: 200, solver: None }
    }
}

impl GeometricFba<'_> {
    /// Stop when every flux range is narrower than this (default 1e-6).
    pub fn tolerance(mut self, tolerance: f64) -> Self {
        self.tolerance = tolerance;
        self
    }

    /// The most rounds of shrinking (default 200).
    pub fn max_rounds(mut self, rounds: usize) -> Self {
        self.max_rounds = rounds;
        self
    }

    /// Solve with this solver instead of the default.
    pub fn solver(mut self, solver: Solver) -> Self {
        self.solver = Some(solver);
        self
    }

    pub fn run(self) -> Result<Solution, Error> {
        let m = self.model;
        let n = m.num_reactions();
        let mut p = problem_for(m, self.solver)?;
        let z = p.optimize()?;
        let objective = p.objective();
        // solved once here, for the fallback if the exact optimum rounds
        // to infeasible; the rounds below keep this feasible region
        keep_optimum(&mut p, z, 1.0)?.solve(&mut p)?;
        // d_j >= |v_j - c_j|, through two rows per reaction whose bounds
        // follow the centers
        let mut rows: Vec<(Row, Row)> = Vec::with_capacity(n);
        let mut distance = Vec::with_capacity(n);
        for j in 0..n {
            let d = p.add_column(0.0.., 0.0).index();
            let upper = p.add_row(&[(j, 1.0), (d, -1.0)], ..=0.0);
            let lower = p.add_row(&[(j, 1.0), (d, 1.0)], 0.0..);
            rows.push((upper, lower));
            distance.push((d, 1.0));
        }
        // the distance budget, loose until the first round sets it
        let budget = p.add_row(&distance, ..);
        let reactions: Vec<usize> = (0..n).collect();
        let mut ranges = ranges_of(&p, &reactions)?;
        // the last minimum-distance solution: feasible, and within the
        // tolerance of the center once the ranges have shrunk
        let mut last: Option<Solution> = None;
        for _ in 0..self.max_rounds {
            let width = ranges.iter().map(|&(lo, hi)| hi - lo).fold(0.0, f64::max);
            if width < self.tolerance {
                break;
            }
            for (j, &(lo, hi)) in ranges.iter().enumerate() {
                let c = 0.5 * (lo + hi);
                p.set_row_bounds(rows[j].0, ..=c);
                p.set_row_bounds(rows[j].1, c..);
            }
            p.set_row_bounds(budget, ..);
            p.set_column_objective(&distance, false);
            let sol = p.solve()?;
            let d = sol.objective;
            last = Some(sol);
            // with an absolute slack well above the solver's tolerances: the
            // distance can be ~1e-6 when the center is nearly feasible
            p.set_row_bounds(budget, ..=d * (1.0 + 1e-7) + 1e-5);
            let next = ranges_of(&p, &reactions)?;
            // stop once a round no longer shrinks the widest range by a tenth:
            // the ranges are then down to the solver's tolerances
            let next_width = next.iter().map(|&(lo, hi)| hi - lo).fold(0.0, f64::max);
            ranges = next;
            if next_width > 0.9 * width {
                break;
            }
        }
        let mut sol = match last {
            Some(s) => s,
            // the optimal fluxes are already unique
            None => {
                p.set_column_objective(&objective, m.maximize);
                p.solve()?
            }
        };
        sol.objective = objective.iter().map(|&(j, c)| c * sol.fluxes[j]).sum();
        Ok(sol)
    }
}

/// FVA ranges of `reactions` on `p` as it stands.
fn ranges_of(p: &crate::FluxProblem, reactions: &[usize]) -> Result<Vec<(f64, f64)>, Error> {
    let tasks: Vec<(usize, bool)> = [false, true].into_iter().flat_map(|max| reactions.iter().map(move |&j| (j, max))).collect();
    let extremes = par_map(p, &tasks, |p, &(j, maximize)| {
        p.set_column_objective(&[(j, 1.0)], maximize);
        p.optimize()
    })
    .into_iter()
    .collect::<Result<Vec<f64>, Error>>()?;
    let (lo, hi) = extremes.split_at(reactions.len());
    Ok(lo.iter().copied().zip(hi.iter().copied()).map(|(a, b)| (a.min(b), a.max(b))).collect())
}
