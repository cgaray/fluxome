//! GIMME (Becker and Palsson 2008): the fluxes that use lowly expressed
//! reactions least, while keeping the objective near its optimum.
//!
//! With threshold `t` and reaction values `x_j`, GIMME solves the LP
//!
//! ```text
//! minimize    sum over x_j < t of (t - x_j) |v_j|
//! subject to  S v = 0,  lb <= v <= ub,  objective >= fraction * optimum
//! ```
//!
//! `|v_j|` is linearized as in pFBA: reactions that run both ways are split
//! into forward and backward parts. The minimum is the *inconsistency
//! score*: 0 when the objective needs no reaction below the threshold.

use std::ops::Index;

use crate::analysis::moma::model_objective;
use crate::analysis::{keep_optimum, problem_for};
use crate::expression::{Combine, Expression, abs_terms, sum};
use crate::stats::quantile;
use crate::{Error, Model, Solution, Solver};

/// GIMME; see [`Model::gimme`].
#[must_use = "call .run() to solve"]
pub struct Gimme<'a> {
    model: &'a Model,
    expression: &'a Expression,
    threshold: Option<f64>,
    fraction: f64,
    and: Combine,
    or: Combine,
    solver: Option<Solver>,
}

/// The result of [`Model::gimme`]. Index it by reaction id or index for
/// fluxes.
#[derive(Debug, Clone)]
pub struct GimmeResult {
    /// The fluxes; `objective` is the model's objective.
    pub solution: Solution,
    /// `sum (t - x_j) |v_j|` over reactions below the threshold: how much
    /// flux the objective needs through lowly expressed reactions.
    pub inconsistency: f64,
    /// The expression threshold used.
    pub threshold: f64,
    /// Reactions below the threshold that carry flux, with their flux.
    pub used_below: Vec<(String, f64)>,
}

impl Model {
    /// GIMME (Becker and Palsson 2008): minimizes the flux through reactions
    /// expressed below a threshold, weighted by how far below, keeping the
    /// objective within `fraction` of its optimum.
    /// `model.gimme(&expr).threshold(t).fraction(0.9).run()?`.
    pub fn gimme<'a>(&'a self, expression: &'a Expression) -> Gimme<'a> {
        Gimme { model: self, expression, threshold: None, fraction: 0.9, and: f64::min, or: sum, solver: None }
    }
}

impl Gimme<'_> {
    /// Reactions expressed below `t` are penalized (default: the median of
    /// the reaction values).
    pub fn threshold(mut self, t: f64) -> Self {
        self.threshold = Some(t);
        self
    }

    /// Fraction of the optimum to keep, in `[0, 1]` (default 0.9).
    pub fn fraction(mut self, fraction: f64) -> Self {
        self.fraction = fraction;
        self
    }

    /// How rules combine gene values (default `f64::min` for `and`, sum for
    /// `or`).
    pub fn rules(mut self, and: Combine, or: Combine) -> Self {
        self.and = and;
        self.or = or;
        self
    }

    /// Solve with this solver instead of the default.
    pub fn solver(mut self, solver: Solver) -> Self {
        self.solver = Some(solver);
        self
    }

    pub fn run(self) -> Result<GimmeResult, Error> {
        let model = self.model;
        let values = self.expression.reaction_values(model, self.and, self.or);
        let t = match self.threshold {
            Some(t) => t,
            None => quantile(values.iter().flatten().copied(), 0.5)
                .ok_or_else(|| Error::Model("no reaction has expression data".into()))?,
        };
        let mut p = problem_for(model, self.solver)?;
        let z = p.optimize()?;
        let mut kept = keep_optimum(&mut p, z, self.fraction)?;
        let mut terms = Vec::new();
        let below: Vec<usize> = (0..values.len()).filter(|&j| values[j].is_some_and(|x| x < t)).collect();
        for &j in &below {
            abs_terms(&mut p, j, t - values[j].unwrap(), &mut terms);
        }
        p.set_column_objective(&terms, false);
        let mut solution = kept.solve(&mut p)?;
        let inconsistency = solution.objective.max(0.0);
        solution.objective = model_objective(model, &solution.fluxes);
        let used_below = below
            .iter()
            .filter(|&&j| solution.fluxes[j].abs() > 1e-9)
            .map(|&j| (model.reactions[j].id.clone(), solution.fluxes[j]))
            .collect();
        Ok(GimmeResult { solution, inconsistency, threshold: t, used_below })
    }
}

impl Index<&str> for GimmeResult {
    type Output = f64;

    /// # Panics
    ///
    /// If the model has no reaction `id`.
    fn index(&self, id: &str) -> &f64 {
        &self.solution[id]
    }
}

impl Index<usize> for GimmeResult {
    type Output = f64;

    fn index(&self, j: usize) -> &f64 {
        &self.solution[j]
    }
}
