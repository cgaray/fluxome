//! iMAT (Shlomi et al. 2008; Zur et al. 2010): the fluxes that agree with
//! the most expression calls.
//!
//! Reactions whose value is at least `high` should carry flux, at least
//! `epsilon` in either direction; reactions at most `low` should carry none.
//! iMAT maximizes the number of reactions that comply, a MILP with big-M
//! rows built from the flux bounds. For a highly expressed reaction `j`
//! with bounds `[lb, ub]`, binaries `y+` and `y-` (the latter only if it can
//! run backwards) force
//!
//! ```text
//! v + y+ (lb - eps) >= lb      (y+ = 1: v >= eps)
//! v + y- (ub + eps) <= ub      (y- = 1: v <= -eps)
//! ```
//!
//! and for a lowly expressed one a binary `z` forces
//!
//! ```text
//! v + z lb >= lb,  v + z ub <= ub      (z = 1: v = 0)
//! ```
//!
//! The objective is `max sum (y+ + y-) + sum z`. The model's own objective
//! isn't optimized. Infinite bounds count as ±10⁶.

use std::ops::Index;

use crate::analysis::moma::model_objective;
use crate::analysis::problem_for;
use crate::expression::{Combine, Expression, sum};
use crate::stats::quantile;
use crate::{Error, Model, Solution, Solver};

/// iMAT; see [`Model::imat`].
#[must_use = "call .run() to solve"]
pub struct Imat<'a> {
    model: &'a Model,
    expression: &'a Expression,
    low: Option<f64>,
    high: Option<f64>,
    epsilon: f64,
    and: Combine,
    or: Combine,
    solver: Option<Solver>,
    time_limit: Option<std::time::Duration>,
}

/// The result of [`Model::imat`]. Index it by reaction id or index for
/// fluxes.
#[derive(Debug, Clone)]
pub struct ImatResult {
    /// The fluxes; `objective` is the model's objective at them.
    pub solution: Solution,
    /// Highly expressed reactions (value `>= high`), in model order.
    pub high: Vec<String>,
    /// Lowly expressed reactions (value `<= low`), in model order.
    pub low: Vec<String>,
    /// The highly expressed reactions that carry flux of at least `epsilon`.
    pub active: Vec<String>,
    /// The lowly expressed reactions that carry no flux.
    pub inactive: Vec<String>,
    /// The thresholds used: `(low, high)`.
    pub thresholds: (f64, f64),
}

impl ImatResult {
    /// The number of reactions that agree with their expression: what iMAT
    /// maximizes.
    pub fn score(&self) -> usize {
        self.active.len() + self.inactive.len()
    }
}

impl Model {
    /// iMAT (Shlomi et al. 2008): the fluxes in which the most highly
    /// expressed reactions carry flux (at least `epsilon`) and the most
    /// lowly expressed ones carry none. A MILP:
    /// `model.imat(&expr).low(l).high(h).epsilon(1.0).run()?`.
    pub fn imat<'a>(&'a self, expression: &'a Expression) -> Imat<'a> {
        Imat {
            model: self,
            expression,
            low: None,
            high: None,
            epsilon: 1.0,
            and: f64::min,
            or: sum,
            solver: None,
            time_limit: None,
        }
    }
}

impl Imat<'_> {
    /// Reactions with values at most `low` should be inactive (default: the
    /// 25th percentile of the reaction values).
    pub fn low(mut self, low: f64) -> Self {
        self.low = Some(low);
        self
    }

    /// Reactions with values at least `high` should be active (default: the
    /// 75th percentile of the reaction values).
    pub fn high(mut self, high: f64) -> Self {
        self.high = Some(high);
        self
    }

    /// The least flux of an active reaction (default 1).
    pub fn epsilon(mut self, epsilon: f64) -> Self {
        self.epsilon = epsilon;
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

    /// Stop the MILP after `limit` and use the best solution found;
    /// `result.solution.optimal` then says whether it was proven optimal.
    pub fn time_limit(mut self, limit: std::time::Duration) -> Self {
        self.time_limit = Some(limit);
        self
    }

    pub fn run(self) -> Result<ImatResult, Error> {
        let model = self.model;
        let values = self.expression.reaction_values(model, self.and, self.or);
        let q = |q: f64| {
            quantile(values.iter().flatten().copied(), q).ok_or_else(|| Error::Model("no reaction has expression data".into()))
        };
        let low = match self.low {
            Some(l) => l,
            None => q(0.25)?,
        };
        let high = match self.high {
            Some(h) => h,
            None => q(0.75)?,
        };
        let eps = self.epsilon;
        if low >= high {
            return Err(Error::Model(format!("iMAT's low threshold {low} is not below its high threshold {high}")));
        }
        if eps.is_nan() || eps <= 0.0 {
            return Err(Error::Model(format!("iMAT's epsilon {eps} is not positive")));
        }
        let mut p = problem_for(model, self.solver)?;
        // Big-M rows are only as strong as the bounds in them, and model
        // bounds (often +-1000) are far looser than what the network can
        // carry. One FVA over the whole feasible space gives each data
        // reaction's real range; using it as bounds and big-M makes the
        // MILP's relaxation much tighter, which helps every solver.
        let data: Vec<usize> =
            values.iter().enumerate().filter(|(_, x)| x.is_some_and(|x| x >= high || x <= low)).map(|(j, _)| j).collect();
        let mut reach: Vec<(f64, f64)> = model.reactions.iter().map(|r| (r.lower_bound, r.upper_bound)).collect();
        if !data.is_empty() {
            let mut fva = model.fva().fraction(0.0).reactions(data.iter().copied());
            if let Some(s) = self.solver {
                fva = fva.solver(s);
            }
            let ranges = fva.run()?;
            for (&j, &(lo, hi)) in ranges.reactions.iter().zip(&ranges.ranges) {
                let (lb, ub) = reach[j];
                // ends within solver tolerance of 0 are 0, and the others get
                // a relative slack so rounding doesn't cut them off; values
                // like 1e-9 would make coefficients below every tolerance
                let snap = |x: f64, widen: f64| if x.abs() < 1e-6 { 0.0 } else { x + widen * 1e-7 * x.abs() };
                let (lo, hi) = (snap(lo, -1.0), snap(hi, 1.0));
                reach[j] = (lb.max(lo).min(ub), ub.min(hi).max(lb));
                p.set_column_bounds(j, reach[j].0, reach[j].1);
            }
        }
        let big = |b: f64| b.clamp(-1e6, 1e6);
        // (reaction, its indicator columns; None if its call is decided
        // by the flux ranges alone)
        let mut highs: Vec<(usize, Option<Vec<usize>>)> = Vec::new();
        let mut lows: Vec<(usize, Option<usize>)> = Vec::new();
        let mut objective = Vec::new();
        let mut binary = |p: &mut crate::FluxProblem| {
            let c = p.add_column(0.0..=1.0, 0.0).index();
            p.set_integer(c, true);
            objective.push((c, 1.0));
            c
        };
        for (j, x) in values.iter().enumerate() {
            let Some(x) = *x else { continue };
            let (lb, ub) = (big(reach[j].0), big(reach[j].1));
            if x >= high {
                // always active in some direction: no choice to make
                if lb >= eps || ub <= -eps {
                    highs.push((j, None));
                    continue;
                }
                let mut ys = Vec::new();
                if ub >= eps {
                    let y = binary(&mut p);
                    p.add_row(&[(j, 1.0), (y, lb - eps)], lb..);
                    ys.push(y);
                }
                if lb <= -eps {
                    let y = binary(&mut p);
                    p.add_row(&[(j, 1.0), (y, ub + eps)], ..=ub);
                    ys.push(y);
                }
                highs.push((j, Some(ys)));
            } else if x <= low {
                // can never carry flux: inactive for free
                if lb == 0.0 && ub == 0.0 {
                    lows.push((j, None));
                    continue;
                }
                let z = binary(&mut p);
                if lb < 0.0 {
                    p.add_row(&[(j, 1.0), (z, lb)], lb..);
                }
                if ub > 0.0 {
                    p.add_row(&[(j, 1.0), (z, ub)], ..=ub);
                }
                lows.push((j, Some(z)));
            }
        }
        p.set_column_objective(&objective, true);
        if let Some(limit) = self.time_limit {
            p.set_time_limit(limit);
            p.keep_incumbent(true);
        }
        let mut solution = p.solve()?;
        solution.objective = model_objective(model, &solution.fluxes);
        let id = |j: usize| model.reactions[j].id.clone();
        let on = |c: usize| solution.values[c] > 0.5;
        Ok(ImatResult {
            high: highs.iter().map(|(j, _)| id(*j)).collect(),
            low: lows.iter().map(|(j, _)| id(*j)).collect(),
            active: highs
                .iter()
                .filter(|(_, ys)| ys.as_ref().is_none_or(|ys| ys.iter().any(|&y| on(y))))
                .map(|(j, _)| id(*j))
                .collect(),
            inactive: lows.iter().filter(|(_, z)| z.is_none_or(on)).map(|(j, _)| id(*j)).collect(),
            thresholds: (low, high),
            solution,
        })
    }
}

impl Index<&str> for ImatResult {
    type Output = f64;

    /// # Panics
    ///
    /// If the model has no reaction `id`.
    fn index(&self, id: &str) -> &f64 {
        &self.solution[id]
    }
}

impl Index<usize> for ImatResult {
    type Output = f64;

    fn index(&self, j: usize) -> &f64 {
        &self.solution[j]
    }
}
