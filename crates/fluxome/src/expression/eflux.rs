//! E-Flux (Colijn et al. 2009): flux bounds proportional to expression.
//!
//! Each reaction's value (through its rule) is divided by a normalizer, the
//! largest value by default, and its bounds are scaled by the result: the
//! most expressed reaction keeps its bounds, a reaction at half of it gets
//! half its bounds, an unexpressed one is blocked. Then the model's
//! objective is optimized as usual.
//!
//! Reactions without a rule or without data keep their bounds, and so do
//! boundary reactions (exchanges, demands, sinks), which aren't counted in
//! the normalizer either, as in eflux.

use crate::analysis::pfba::pfba_on;
use crate::analysis::problem_for;
use crate::expression::{Combine, Expression, sum};
use crate::stats::quantile;
use crate::{Error, Model, Solution, Solver};

/// What E-Flux divides reaction values by; see [`Eflux::normalize`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Normalize {
    /// The largest reaction value (the default): that reaction keeps its
    /// bounds.
    Max,
    /// The `q`-quantile of the reaction values, e.g. `Quantile(0.95)`, which
    /// an outlier can't dominate; reactions above it keep their bounds.
    Quantile(f64),
    /// A fixed value; reactions above it keep their bounds.
    Value(f64),
}

/// E-Flux; see [`Model::eflux`].
#[must_use = "call .run() to solve"]
pub struct Eflux<'a> {
    model: &'a Model,
    expression: &'a Expression,
    normalize: Normalize,
    pfba: bool,
    and: Combine,
    or: Combine,
    solver: Option<Solver>,
}

impl Model {
    /// E-Flux (Colijn et al. 2009): scales each reaction's bounds by its
    /// expression relative to the most expressed reaction, then optimizes
    /// the model's objective. `model.eflux(&expr).run()?`; `.pfba(true)`
    /// returns the optimal fluxes with the least total flux.
    ///
    /// Expression must be non-negative (exponentiate log-scale data first).
    pub fn eflux<'a>(&'a self, expression: &'a Expression) -> Eflux<'a> {
        Eflux { model: self, expression, normalize: Normalize::Max, pfba: false, and: f64::min, or: sum, solver: None }
    }
}

impl Eflux<'_> {
    /// What reaction values are divided by (default [`Normalize::Max`]).
    /// Scaled values above 1 are capped at 1: no bound grows.
    pub fn normalize(mut self, normalize: Normalize) -> Self {
        self.normalize = normalize;
        self
    }

    /// Return the parsimonious optimum (least total flux) instead of any
    /// optimum (default false).
    pub fn pfba(mut self, pfba: bool) -> Self {
        self.pfba = pfba;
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

    /// Each reaction's bound scale in `[0, 1]`, or `None` where bounds are
    /// kept (no rule, no data, or a boundary reaction).
    pub fn scales(&self) -> Result<Vec<Option<f64>>, Error> {
        let model = self.model;
        let values: Vec<Option<f64>> = self
            .expression
            .reaction_values(model, self.and, self.or)
            .into_iter()
            .zip(&model.reactions)
            .map(|(x, r)| x.filter(|_| !r.is_boundary()))
            .collect();
        if let Some((j, x)) = values.iter().enumerate().find_map(|(j, x)| x.filter(|x| *x < 0.0).map(|x| (j, x))) {
            return Err(Error::Model(format!(
                "E-Flux needs non-negative expression, but reaction {} has {x} (exponentiate log-scale data first)",
                model.reactions[j].id
            )));
        }
        if values.iter().all(Option::is_none) {
            // most likely the data's gene ids aren't the model's
            return Err(Error::Model("no reaction has expression data".into()));
        }
        let known = || values.iter().flatten().copied();
        let norm = match self.normalize {
            Normalize::Max => known().fold(None, |m: Option<f64>, x| Some(m.map_or(x, |m| m.max(x)))),
            Normalize::Quantile(q) if (0.0..=1.0).contains(&q) => quantile(known(), q),
            Normalize::Quantile(q) => return Err(Error::Model(format!("quantile {q} is not in [0, 1]"))),
            Normalize::Value(v) => Some(v),
        };
        let norm = norm.expect("some reaction has expression data");
        if norm.is_nan() || norm <= 0.0 {
            return Err(Error::Model(format!("E-Flux normalizer {norm} is not positive (is all expression zero?)")));
        }
        Ok(values.into_iter().map(|x| x.map(|x| (x / norm).min(1.0))).collect())
    }

    /// The model with E-Flux bounds, e.g. for FVA or sampling.
    pub fn model(&self) -> Result<Model, Error> {
        let mut m = self.model.clone();
        for (r, scale) in m.reactions.iter_mut().zip(self.scales()?) {
            match scale {
                // 0 * inf would be NaN
                Some(0.0) => (r.lower_bound, r.upper_bound) = (0.0, 0.0),
                Some(s) => (r.lower_bound, r.upper_bound) = (r.lower_bound * s, r.upper_bound * s),
                None => {}
            }
        }
        Ok(m)
    }

    pub fn run(self) -> Result<Solution, Error> {
        let m = self.model()?;
        let mut p = problem_for(&m, self.solver)?;
        if self.pfba {
            let z = p.optimize()?;
            pfba_on(&mut p, z, 1.0)
        } else {
            p.solve()
        }
    }
}
