//! Flux balance analysis: optimize the model's objective.

use crate::{Error, FluxProblem, Model, Solution, Solver};

impl Model {
    /// Flux balance analysis: an optimal flux distribution for the model's
    /// objective. To solve variants of the model repeatedly, use
    /// [`Model::problem`].
    pub fn fba(&self) -> Result<Solution, Error> {
        super::problem_for(self, None)?.solve()
    }

    /// The model's LP, to change bounds or the objective and re-solve.
    ///
    /// # Panics
    ///
    /// If the model holds a number the LP can't; see [`FluxProblem::new`].
    pub fn problem(&self) -> FluxProblem {
        FluxProblem::new(self)
    }

    /// Like [`Model::problem`], solved with `solver`; an error if this build
    /// doesn't include it.
    pub fn problem_with(&self, solver: Solver) -> Result<FluxProblem, Error> {
        FluxProblem::with_solver(self, solver)
    }
}
