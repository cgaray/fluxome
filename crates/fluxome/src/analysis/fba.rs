//! Flux balance analysis: optimize the model's objective.

use crate::{Error, FluxProblem, Model, Solution};

impl Model {
    /// Flux balance analysis: an optimal flux distribution for the model's
    /// objective. To solve variants of the model repeatedly, use
    /// [`Model::problem`].
    pub fn fba(&self) -> Result<Solution, Error> {
        self.problem().solve()
    }

    /// The model's LP, to change bounds or the objective and re-solve.
    pub fn problem(&self) -> FluxProblem {
        FluxProblem::new(self)
    }
}
