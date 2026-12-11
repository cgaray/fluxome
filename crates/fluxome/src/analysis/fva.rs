//! Flux variability analysis (Mahadevan & Schilling 2003): the range of each
//! reaction's flux among the solutions within `fraction` of the optimum.
//!
//! The objective is fixed with one added row, then every reaction is
//! minimized and maximized; solves run in parallel, each thread
//! warm-starting from its previous solve. A reaction that some solution
//! already has at its bound needs no LP for that side.

use std::ops::Index;
use std::sync::atomic::{AtomicBool, Ordering};

use crate::analysis::loops::{cycle_free, cyclic_reactions, loopless_problem};
use crate::analysis::{keep_optimum, par_map, par_map_with, problem_for};
use crate::ids::{Ids, Key};
use crate::{Error, FluxProblem, Model, Solver};

/// Flux variability analysis of a model; see [`Model::fva`].
#[must_use = "call .run() to solve"]
pub struct Fva<'a> {
    model: &'a Model,
    fraction: f64,
    reactions: Option<Result<Vec<usize>, Error>>,
    solver: Option<Solver>,
    loopless: bool,
}

impl Model {
    /// Flux variability analysis: each reaction's flux range at the optimum.
    /// `model.fva().run()?` analyzes every reaction; narrow it with
    /// `.reactions(["PGI", "PFK"])`, and relax the optimum with
    /// `.fraction(0.9)`.
    pub fn fva(&self) -> Fva<'_> {
        Fva { model: self, fraction: 1.0, reactions: None, solver: None, loopless: false }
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

    /// Solve with this solver instead of the default.
    pub fn solver(mut self, solver: Solver) -> Self {
        self.solver = Some(solver);
        self
    }

    /// Ranges over loopless flux distributions only: no internal cycles.
    /// Each extreme of the LP is checked with CycleFreeFlux. Where
    /// removing the cycles changes the extreme, the extreme is re-solved
    /// as a MILP with the loop law (Schellenberger et al. 2011), so this is
    /// exact but can be slow for large models.
    pub fn loopless(mut self) -> Self {
        self.loopless = true;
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
        let mut p = problem_for(self.model, self.solver)?;
        let first = match p.solve() {
            // the whole feasible space doesn't need a finite optimum
            Err(e) if e.is_unbounded() && self.fraction == 0.0 => None,
            r => Some(r?),
        };
        let optimum = match &first {
            Some(sol) => sol.objective,
            None if p.maximizing() => f64::INFINITY,
            None => f64::NEG_INFINITY,
        };
        let witnesses = Witnesses::new(&p);
        if self.fraction > 0.0 {
            let mut kept = keep_optimum(&mut p, optimum, self.fraction)?;
            // re-solve once so the threads' copies start from a basis of this shape
            witnesses.note(&kept.solve(&mut p)?.fluxes);
        } else if let Some(sol) = &first {
            witnesses.note(&sol.fluxes);
        }
        // all minimizations, then all maximizations: consecutive solves of
        // neighboring reactions in the same direction are close, while the
        // minimum and maximum of one reaction are at opposite ends of the
        // polytope (4-10x more simplex iterations when alternating)
        let tasks: Vec<(usize, bool)> =
            [false, true].into_iter().flat_map(|max| reactions.iter().map(move |&j| (j, max))).collect();
        if self.loopless {
            let extremes = loopless_extremes(self.model, &p, &tasks, optimum, self.fraction, self.solver)?;
            let (minima, maxima) = extremes.split_at(reactions.len());
            let ranges = minima.iter().copied().zip(maxima.iter().copied()).collect();
            return Ok(FvaResult { optimum, reactions, ranges, ids: self.model.reaction_ids().clone() });
        }
        let extremes = par_map(&p, &tasks, |p, &(j, maximize)| -> Result<f64, Error> {
            if let Some(bound) = witnesses.known(j, maximize) {
                return Ok(bound);
            }
            p.set_column_objective(&[(j, 1.0)], maximize);
            match p.solve() {
                Ok(sol) => {
                    witnesses.note(&sol.fluxes);
                    Ok(sol.objective)
                }
                Err(e) if e.is_unbounded() => Ok(if maximize { f64::INFINITY } else { f64::NEG_INFINITY }),
                Err(e) => Err(e),
            }
        })
        .into_iter()
        .collect::<Result<Vec<f64>, _>>()?;
        let (minima, maxima) = extremes.split_at(reactions.len());
        let ranges = minima.iter().copied().zip(maxima.iter().copied()).collect();
        Ok(FvaResult { optimum, reactions, ranges, ids: self.model.reaction_ids().clone() })
    }
}

/// The loopless extreme of each `(reaction, maximize)` task: the LP's
/// extreme if CycleFreeFlux keeps it (a loopless solution reaches it),
/// else the loop-law MILP's. Witnesses don't apply: a solution with loops
/// at a bound says nothing about loopless ones.
fn loopless_extremes(
    model: &Model,
    p: &FluxProblem,
    tasks: &[(usize, bool)],
    optimum: f64,
    fraction: f64,
    solver: Option<Solver>,
) -> Result<Vec<f64>, Error> {
    let cyclic = cyclic_reactions(model, solver)?;
    let cff = problem_for(model, solver)?;
    // each task's loopless extreme, if settled, or else a loopless solution
    // to start its MILP from
    type First = (Option<f64>, Option<Vec<f64>>);
    let first: Vec<First> = par_map_with(
        || (p.clone(), cff.clone()),
        tasks,
        |(p, cff), &(j, maximize)| -> Result<First, Error> {
            p.set_column_objective(&[(j, 1.0)], maximize);
            if !cyclic[j] {
                // no cycle runs through j, so removing cycles can't change it
                return match p.optimize() {
                    Ok(z) => Ok((Some(z), None)),
                    Err(e) if e.is_unbounded() => Ok((None, None)),
                    Err(e) => Err(e),
                };
            }
            let sol = match p.solve() {
                Ok(s) => s,
                Err(e) if e.is_unbounded() => return Ok((None, None)),
                Err(e) => return Err(e),
            };
            let z = sol.objective;
            // if removing cycles fails numerically, the MILP settles it
            let clean = match cycle_free(cff, model, &sol.fluxes, None) {
                Ok(c) => c,
                Err(e) if e.is_infeasible() || matches!(e, Error::Solver(_)) => return Ok((None, None)),
                Err(e) => return Err(e),
            };
            let at = |v: &[f64]| (v[j] - z).abs() <= 1e-7 * z.abs().max(1.0);
            if at(&clean.fluxes) {
                return Ok((Some(z), None));
            }
            // removing every cycle moved j, but a loopless solution may still
            // reach z: hold j there, remove the other cycles, and check that
            // what is left has no cycle through j either
            let held = match cycle_free(cff, model, &sol.fluxes, Some(j)) {
                Ok(h) => h,
                Err(e) if e.is_infeasible() || matches!(e, Error::Solver(_)) => return Ok((None, Some(clean.fluxes))),
                Err(e) => return Err(e),
            };
            Ok(match cycle_free(cff, model, &held.fluxes, None) {
                Ok(again) if at(&again.fluxes) => (Some(z), None),
                _ => (None, Some(clean.fluxes)),
            })
        },
    )
    .into_iter()
    .collect::<Result<_, _>>()?;
    let pending: Vec<usize> = (0..tasks.len()).filter(|&k| first[k].0.is_none()).collect();
    let mut out: Vec<f64> = first.iter().map(|z| z.0.unwrap_or(f64::NAN)).collect();
    if !pending.is_empty() {
        // the plain ranges of the cyclic reactions bound their loopless
        // ones, so they cap the big-Ms
        let cyclic_ids: Vec<usize> = (0..model.num_reactions()).filter(|&j| cyclic[j]).collect();
        let mut range: Vec<(f64, f64)> = model.reactions.iter().map(|r| (r.lower_bound, r.upper_bound)).collect();
        if !cyclic_ids.is_empty() {
            let mut fva = model.fva().fraction(fraction).reactions(cyclic_ids.iter().copied());
            if let Some(s) = solver {
                fva = fva.solver(s);
            }
            let plain = fva.run()?;
            for (&j, &(lo, hi)) in plain.reactions.iter().zip(&plain.ranges) {
                let pad = |x: f64| 1e-6 * x.abs().max(1.0);
                range[j] = (lo - pad(lo), hi + pad(hi));
            }
        }
        // Cycles reach the bounds, so those ranges are often +-1e6, and
        // big-Ms that large make the MILP numerically fragile. Start from a
        // cap of 1e4 on the cyclic fluxes and raise it 100-fold for every
        // task whose solution presses against it, until none does or the cap
        // reaches the ranges.
        let mut cap = 1e4;
        let mut todo = pending.clone();
        while !todo.is_empty() {
            let reach: Vec<(f64, f64)> = range.iter().map(|&(lo, hi)| (lo.max(-cap), hi.min(cap))).collect();
            let (mut milp, indicators) = loopless_problem(model, &cyclic, &reach, solver)?;
            if fraction > 0.0 && optimum.is_finite() {
                // the loop law can cost a little objective: keep the
                // rounding tolerance here
                keep_optimum(&mut milp, optimum, fraction)?.relax(&mut milp);
            }
            let capped: Vec<bool> = range.iter().map(|&(lo, hi)| lo < -cap || hi > cap).collect();
            let solved = par_map(&milp, &todo, |milp, &k| -> Result<(f64, bool), Error> {
                let (j, maximize) = tasks[k];
                milp.set_column_objective(&[(j, 1.0)], maximize);
                // start from the loopless solution CycleFreeFlux found: its
                // directions fix the indicators, and the solver completes
                // the potentials
                match &first[k].1 {
                    Some(v) if v.iter().all(|x| x.abs() < 0.999 * cap) => {
                        let mut start: Vec<(usize, f64)> = v.iter().copied().enumerate().collect();
                        start.extend(indicators.iter().map(|&(i, a)| (a, if v[i] > 1e-9 { 1.0 } else { 0.0 })));
                        milp.set_mip_start(&start);
                    }
                    _ => milp.set_mip_start(&[]),
                }
                match milp.solve() {
                    Ok(s) => {
                        let presses =
                            (0..model.num_reactions()).any(|i| cyclic[i] && capped[i] && s.fluxes[i].abs() >= 0.999 * cap);
                        Ok((s.objective, presses))
                    }
                    Err(e) if e.is_unbounded() => Ok((if maximize { f64::INFINITY } else { f64::NEG_INFINITY }, false)),
                    Err(e) => Err(e),
                }
            });
            let mut again = Vec::new();
            for (&k, r) in todo.iter().zip(solved) {
                let (z, presses) = r?;
                out[k] = z;
                if presses && cap < 1e7 {
                    again.push(k);
                }
            }
            todo = again;
            cap *= 100.0;
        }
    }
    Ok(out)
}

/// Which reactions some solution in the optimal face has at a bound: that
/// bound is then the reaction's minimum or maximum, and its LP can be
/// skipped. Every solve of the scan contributes, so the later reactions of
/// a scan often need no LP at all.
struct Witnesses {
    bounds: Vec<(f64, f64)>,
    at_lower: Vec<AtomicBool>,
    at_upper: Vec<AtomicBool>,
}

impl Witnesses {
    fn new(p: &FluxProblem) -> Witnesses {
        let n = p.num_reactions();
        Witnesses {
            bounds: (0..n).map(|j| p.column_bounds(j)).collect(),
            at_lower: (0..n).map(|_| AtomicBool::new(false)).collect(),
            at_upper: (0..n).map(|_| AtomicBool::new(false)).collect(),
        }
    }

    fn note(&self, fluxes: &[f64]) {
        let hits = |v: f64, bound: f64| bound.is_finite() && (v - bound).abs() <= 1e-9 * bound.abs().max(1.0);
        for (j, (&v, &(lo, hi))) in fluxes.iter().zip(&self.bounds).enumerate() {
            if hits(v, lo) {
                self.at_lower[j].store(true, Ordering::Relaxed);
            }
            if hits(v, hi) {
                self.at_upper[j].store(true, Ordering::Relaxed);
            }
        }
    }

    fn known(&self, j: usize, maximize: bool) -> Option<f64> {
        let (lo, hi) = self.bounds[j];
        if maximize {
            self.at_upper[j].load(Ordering::Relaxed).then_some(hi)
        } else {
            self.at_lower[j].load(Ordering::Relaxed).then_some(lo)
        }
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
