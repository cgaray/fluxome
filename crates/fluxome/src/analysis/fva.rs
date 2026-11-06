//! Flux variability analysis (Mahadevan & Schilling 2003): the range of each
//! reaction's flux among the solutions within `fraction` of the optimum.
//!
//! The objective is fixed with one added row, then every reaction is
//! minimized and maximized; solves run in parallel, each thread
//! warm-starting from its previous solve.

use std::ops::Index;

use crate::analysis::{keep_optimum, par_map};
use crate::ids::{Ids, Key};
use crate::{Error, FluxProblem, Model};

/// Flux variability analysis of a model; see [`Model::fva`].
#[must_use = "call .run() to solve"]
pub struct Fva<'a> {
    model: &'a Model,
    fraction: f64,
    reactions: Option<Result<Vec<usize>, Error>>,
}

impl Model {
    /// Flux variability analysis: each reaction's flux range at the optimum.
    /// `model.fva().run()?` analyzes every reaction; narrow it with
    /// `.reactions(["PGI", "PFK"])`, and relax the optimum with
    /// `.fraction(0.9)`.
    pub fn fva(&self) -> Fva<'_> {
        Fva { model: self, fraction: 1.0, reactions: None }
    }
}

impl Fva<'_> {
    /// Fraction of the optimum to keep, in `[0, 1]` (default 1); 0 gives the
    /// ranges over the whole feasible space.
    pub fn fraction(mut self, fraction: f64) -> Self {
        self.fraction = fraction;
        self
    }

    /// Analyze only these reactions (ids or indices).
    pub fn reactions<K: Key>(mut self, reactions: impl IntoIterator<Item = K>) -> Self {
        self.reactions = Some(reactions.into_iter().map(|r| self.model.require_reaction(r)).collect());
        self
    }

    pub fn run(self) -> Result<FvaResult, Error> {
        let reactions = match self.reactions {
            Some(r) => r?,
            None => (0..self.model.num_reactions()).collect(),
        };
        if !(0.0..=1.0).contains(&self.fraction) {
            return Err(Error::Model(format!("fraction of the optimum {} is not in [0, 1]", self.fraction)));
        }
        let mut p = FluxProblem::new(self.model);
        let optimum = match p.optimize() {
            // the whole feasible space doesn't need a finite optimum
            Err(e) if e.is_unbounded() && self.fraction == 0.0 => {
                if p.maximizing() {
                    f64::INFINITY
                } else {
                    f64::NEG_INFINITY
                }
            }
            r => r?,
        };
        if self.fraction > 0.0 {
            keep_optimum(&mut p, optimum, self.fraction)?;
            // re-solve once so the threads' copies start from a basis of this shape
            p.optimize()?;
        }
        let ranges = par_map(&p, &reactions, |p, &j| -> Result<(f64, f64), Error> {
            let mut extreme = |maximize: bool| {
                p.set_column_objective(&[(j, 1.0)], maximize);
                match p.optimize() {
                    Err(e) if e.is_unbounded() => Ok(if maximize { f64::INFINITY } else { f64::NEG_INFINITY }),
                    r => r,
                }
            };
            Ok((extreme(false)?, extreme(true)?))
        })
        .into_iter()
        .collect::<Result<_, _>>()?;
        Ok(FvaResult { optimum, reactions, ranges, ids: self.model.reaction_ids().clone() })
    }
}

/// Flux ranges; index by reaction id or index: `r["PGI"]` is `(min, max)`.
#[derive(Debug, Clone)]
pub struct FvaResult {
    /// The optimum of the model's objective (infinite if it is unbounded,
    /// which only `fraction(0.0)` allows).
    pub optimum: f64,
    /// The analyzed reactions' indices.
    pub reactions: Vec<usize>,
    /// `(min, max)` per entry of `reactions`; infinite if unbounded.
    pub ranges: Vec<(f64, f64)>,
    ids: Ids,
}

impl FvaResult {
    /// A reaction's `(min, max)`; an error if it wasn't analyzed.
    pub fn range(&self, reaction: impl Key) -> Result<(f64, f64), Error> {
        let j = self.ids.require(reaction)?;
        self.reactions
            .iter()
            .position(|&r| r == j)
            .map(|k| self.ranges[k])
            .ok_or_else(|| Error::Model(format!("reaction {:?} wasn't analyzed", self.ids.id(j))))
    }

    /// `(reaction id, min, max)` for every analyzed reaction.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = (&str, f64, f64)> {
        self.reactions.iter().zip(&self.ranges).map(|(&j, &(lo, hi))| (self.ids.id(j), lo, hi))
    }
}

impl<K: Key> Index<K> for FvaResult {
    type Output = (f64, f64);

    /// # Panics
    ///
    /// If the reaction is unknown or wasn't analyzed; [`FvaResult::range`]
    /// returns an error instead.
    fn index(&self, reaction: K) -> &(f64, f64) {
        let k = self
            .ids
            .require(reaction)
            .and_then(|j| {
                self.reactions
                    .iter()
                    .position(|&r| r == j)
                    .ok_or_else(|| Error::Model(format!("reaction {:?} wasn't analyzed", self.ids.id(j))))
            })
            .unwrap_or_else(|e| panic!("{e}"));
        &self.ranges[k]
    }
}
