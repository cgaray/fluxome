//! FASTCC and FASTCORE (Vlassis, Pacheco & Sauter 2014).
//!
//! - **FASTCC** finds the consistent reactions: those that can carry a flux
//!   of at least `epsilon` in some steady state. It needs a few LPs where
//!   FVA needs two per reaction.
//! - **FASTCORE** builds a context-specific model: a small consistent
//!   subnetwork that contains every reaction of a given core set, such as
//!   the reactions of highly expressed genes.
//!
//! ```no_run
//! # fn main() -> fluxome::Result<()> {
//! let model = fluxome::read("recon.xml")?;
//! let consistent = model.fastcc().run()?;               // reaction ids
//! let tissue = model.fastcore(["PGK", "PYK", "CS"]).run()?;
//! println!("{} of {} reactions", tissue.len(), model.num_reactions());
//! # Ok(())
//! # }
//! ```
//!
//! Both work on the LPs of the paper:
//! - **LP-7** maximizes how many reactions of a set `J` carry at least
//!   `epsilon`, through capped indicators `0 <= z_j <= epsilon`,
//!   `z_j <= v_j`.
//! - **LP-9** minimizes the L1 norm of the fluxes outside the core while
//!   some core reactions carry at least `epsilon`.
//!
//! Reversible reactions are tried in both directions ("flipping"), and
//! one at a time when a set stalls. Each LP is kept between calls and only
//! its bounds and objective change, so the solves warm-start.

use std::collections::BTreeSet;

use crate::analysis::problem_for;
use crate::ids::Key;
use crate::{Error, FluxProblem, Model, Row, Solver};

/// FASTCC of a model; see [`Model::fastcc`].
#[must_use = "call .run() to solve"]
pub struct Fastcc<'a> {
    model: &'a Model,
    epsilon: f64,
    solver: Option<Solver>,
}

/// FASTCORE of a model; see [`Model::fastcore`].
#[must_use = "call .run() to solve"]
pub struct Fastcore<'a> {
    model: &'a Model,
    core: Result<Vec<usize>, Error>,
    epsilon: f64,
    solver: Option<Solver>,
}

impl Model {
    /// FASTCC: the ids of the consistent reactions, those that can carry at
    /// least `.epsilon(e)` (default 1e-4) in some steady state.
    pub fn fastcc(&self) -> Fastcc<'_> {
        Fastcc { model: self, epsilon: 1e-4, solver: None }
    }

    /// FASTCORE: the ids of a small consistent subnetwork containing the
    /// `core` reactions. `self` should be consistent (see
    /// [`Model::fastcc`]); core reactions that can't carry flux are an
    /// error. Forced fluxes (positive lower bounds) are relaxed to 0, as the
    /// method requires.
    pub fn fastcore<K: Key>(&self, core: impl IntoIterator<Item = K>) -> Fastcore<'_> {
        let core = core.into_iter().map(|k| self.require_reaction(k)).collect();
        Fastcore { model: self, core, epsilon: 1e-4, solver: None }
    }
}

impl Fastcc<'_> {
    /// The least flux that counts as carrying flux (default 1e-4).
    pub fn epsilon(mut self, epsilon: f64) -> Self {
        self.epsilon = epsilon;
        self
    }

    /// Solve with this solver instead of the default.
    pub fn solver(mut self, solver: Solver) -> Self {
        self.solver = Some(solver);
        self
    }

    pub fn run(self) -> Result<Vec<String>, Error> {
        let m = self.model;
        match self.fast() {
            // LP-7 assumes zero flux is feasible (its z_j <= v_j forces
            // v_j >= 0). With forced fluxes (a biomass or maintenance lower
            // bound) it can be infeasible; FVA is exact then.
            Err(e) if e.is_infeasible() && !zero_feasible(m) => {
                let mut fva = m.fva().fraction(0.0);
                if let Some(s) = self.solver {
                    fva = fva.solver(s);
                }
                let ranges = fva.run()?;
                Ok(ranges.iter().filter(|(_, lo, hi)| *lo < -TINY || *hi > TINY).map(|(id, _, _)| id.to_string()).collect())
            }
            r => r,
        }
    }

    fn fast(&self) -> Result<Vec<String>, Error> {
        let m = self.model;
        let mut lps = Lps::new(m, self.epsilon, self.solver)?;
        let n = m.num_reactions();
        let reversible: Vec<bool> = m.reactions.iter().map(|r| r.lower_bound < 0.0).collect();
        let forward: Vec<usize> = (0..n).filter(|&j| !reversible[j] && m.reactions[j].upper_bound > 0.0).collect();
        // irreversible reactions: one LP-7 settles which can carry flux
        let mut consistent: BTreeSet<usize> = lps.lp7(&forward, &[])?;
        let mut todo: Vec<usize> = (0..n).filter(|&j| reversible[j] && !consistent.contains(&j)).collect();
        let (mut flipped, mut singleton) = (false, false);
        while !todo.is_empty() {
            let set: Vec<usize> = if singleton { vec![todo[0]] } else { todo.clone() };
            let (fwd, bwd): (Vec<usize>, Vec<usize>) = if flipped { (vec![], set.clone()) } else { (set.clone(), vec![]) };
            let found = lps.lp7(&fwd, &bwd)?;
            consistent.extend(&found);
            if todo.iter().any(|j| consistent.contains(j)) {
                todo.retain(|j| !consistent.contains(j));
                flipped = false;
            } else if !flipped {
                flipped = true;
            } else {
                flipped = false;
                if singleton {
                    // neither direction alone: inconsistent
                    todo.remove(0);
                } else {
                    singleton = true;
                }
            }
        }
        // LP-7 only sees fluxes of at least epsilon; confirm each rejected
        // reaction directly, since some carry only tiny fluxes (e.g. trace
        // cofactors of a biomass reaction)
        for j in (0..n).filter(|j| !consistent.contains(j)).collect::<Vec<_>>() {
            if consistent.contains(&j) {
                continue;
            }
            let (lb, ub) = (m.reactions[j].lower_bound, m.reactions[j].upper_bound);
            for forward in [true, false] {
                if (forward && ub > 0.0) || (!forward && lb < 0.0) {
                    let (reach, support) = lps.max_flux(j, forward)?;
                    if reach > TINY {
                        consistent.extend(support);
                        break;
                    }
                }
            }
        }
        Ok(consistent.into_iter().map(|j| m.reactions[j].id.clone()).collect())
    }
}

/// Fluxes at or below this count as zero.
const TINY: f64 = 1e-9;

impl Fastcore<'_> {
    /// The least flux that counts as carrying flux (default 1e-4).
    pub fn epsilon(mut self, epsilon: f64) -> Self {
        self.epsilon = epsilon;
        self
    }

    /// Solve with this solver instead of the default.
    pub fn solver(mut self, solver: Solver) -> Self {
        self.solver = Some(solver);
        self
    }

    pub fn run(self) -> Result<Vec<String>, Error> {
        // like the paper, FASTCORE needs zero flux to be feasible: forced
        // fluxes (a biomass or maintenance lower bound) are relaxed to 0
        let relaxed;
        let m = if zero_feasible(self.model) {
            self.model
        } else {
            let mut r = self.model.clone();
            for x in &mut r.reactions {
                x.lower_bound = x.lower_bound.min(0.0);
                x.upper_bound = x.upper_bound.max(0.0);
            }
            for c in &mut r.constraints {
                c.lower_bound = c.lower_bound.min(0.0);
                c.upper_bound = c.upper_bound.max(0.0);
            }
            relaxed = r;
            &relaxed
        };
        let core: BTreeSet<usize> = self.core?.into_iter().collect();
        let n = m.num_reactions();
        let mut lps = Lps::new(m, self.epsilon, self.solver)?;
        let reversible: Vec<bool> = m.reactions.iter().map(|r| r.lower_bound < 0.0).collect();
        let mut penalized: BTreeSet<usize> = (0..n).filter(|j| !core.contains(j)).collect();
        // the irreversible core first
        let irreversible: Vec<usize> = core.iter().copied().filter(|&j| !reversible[j]).collect();
        // reactions that one LP can't activate together are retried below,
        // one at a time
        let mut active = lps.sparse_mode(&irreversible, &[], &penalized)?;
        let mut todo: Vec<usize> = core.iter().copied().filter(|j| !active.contains(j)).collect();
        let (mut flipped, mut singleton) = (false, false);
        while !todo.is_empty() {
            penalized.retain(|j| !active.contains(j));
            let set: Vec<usize> = if singleton { vec![todo[0]] } else { todo.clone() };
            let (fwd, bwd): (Vec<usize>, Vec<usize>) = if flipped { (vec![], set.clone()) } else { (set.clone(), vec![]) };
            active.extend(lps.sparse_mode(&fwd, &bwd, &penalized)?);
            if todo.iter().any(|j| active.contains(j)) {
                todo.retain(|j| !active.contains(j));
                flipped = false;
            } else if !flipped && set.iter().all(|&j| reversible[j]) {
                flipped = true;
            } else if !singleton {
                flipped = false;
                singleton = true;
            } else {
                // not even alone at epsilon: force half of what it can carry
                let j = todo[0];
                let mut found = false;
                for forward in [true, false] {
                    let (lb, ub) = (m.reactions[j].lower_bound, m.reactions[j].upper_bound);
                    if (forward && ub > 0.0) || (!forward && lb < 0.0) {
                        let (reach, _) = lps.max_flux(j, forward)?;
                        if reach > TINY {
                            active.extend(lps.lp9(&[(j, forward, reach / 2.0)], &penalized)?);
                            found = true;
                            break;
                        }
                    }
                }
                if !found {
                    return Err(Error::Model(format!(
                        "core reaction {:?} can't carry flux (run FASTCC on the model first)",
                        m.reactions[j].id
                    )));
                }
                todo.retain(|j| !active.contains(j));
                (flipped, singleton) = (false, true);
            }
        }
        Ok(active.into_iter().map(|j| m.reactions[j].id.clone()).collect())
    }
}

/// LP-7 and LP-9 over one model, kept between calls.
struct Lps<'a> {
    model: &'a Model,
    epsilon: f64,
    /// LP-7: indicators `zf_j <= v_j` and `zb_j <= -v_j`, capped at
    /// epsilon; the rows of reactions outside the set are left free.
    lp7: FluxProblem,
    zf: Vec<(usize, Row)>,
    zb: Vec<(usize, Row)>,
    /// LP-9: `t_j >= |v_j|`; the objective sums the penalized `t`.
    lp9: FluxProblem,
    t: Vec<usize>,
}

impl<'a> Lps<'a> {
    fn new(model: &'a Model, epsilon: f64, solver: Option<Solver>) -> Result<Lps<'a>, Error> {
        let n = model.num_reactions();
        let mut lp7 = problem_for(model, solver)?;
        let (mut zf, mut zb) = (Vec::with_capacity(n), Vec::with_capacity(n));
        for j in 0..n {
            let f = lp7.add_column(0.0..=0.0, 0.0).index();
            let b = lp7.add_column(0.0..=0.0, 0.0).index();
            let rf = lp7.add_row(&[(f, 1.0), (j, -1.0)], ..);
            let rb = lp7.add_row(&[(b, 1.0), (j, 1.0)], ..);
            zf.push((f, rf));
            zb.push((b, rb));
        }
        let mut lp9 = problem_for(model, solver)?;
        let mut t = Vec::with_capacity(n);
        for j in 0..n {
            let c = lp9.add_column(0.0.., 0.0).index();
            lp9.add_row(&[(c, 1.0), (j, -1.0)], 0.0..);
            lp9.add_row(&[(c, 1.0), (j, 1.0)], 0.0..);
            t.push(c);
        }
        Ok(Lps { model, epsilon, lp7, zf, zb, lp9, t })
    }

    /// LP-7: the reactions carrying at least 0.99 epsilon in a solution that
    /// maximizes how many of `fwd` carry epsilon forward and `bwd` backward.
    fn lp7(&mut self, fwd: &[usize], bwd: &[usize]) -> Result<BTreeSet<usize>, Error> {
        let (n, e) = (self.model.num_reactions(), self.epsilon);
        for j in 0..n {
            for &(z, row) in [&self.zf[j], &self.zb[j]] {
                self.lp7.set_column_bounds(z, 0.0, 0.0);
                self.lp7.set_row_bounds(row, ..);
            }
        }
        let mut objective = Vec::with_capacity(fwd.len() + bwd.len());
        for &j in fwd {
            let (z, row) = self.zf[j];
            self.lp7.set_column_bounds(z, 0.0, e);
            self.lp7.set_row_bounds(row, ..=0.0);
            objective.push((z, 1.0));
        }
        for &j in bwd {
            let (z, row) = self.zb[j];
            self.lp7.set_column_bounds(z, 0.0, e);
            self.lp7.set_row_bounds(row, ..=0.0);
            objective.push((z, 1.0));
        }
        if objective.is_empty() {
            return Ok(BTreeSet::new());
        }
        self.lp7.set_column_objective(&objective, true);
        let sol = solve_feasible(&mut self.lp7)?;
        Ok((0..n).filter(|&j| sol.fluxes[j].abs() >= 0.99 * e).collect())
    }

    /// FASTCORE's findSparseMode: LP-7 on the set, then LP-9 forcing the
    /// reactions LP-7 activated while using as little of `penalized` as
    /// possible. Returns the reactions of the sparse mode.
    fn sparse_mode(&mut self, fwd: &[usize], bwd: &[usize], penalized: &BTreeSet<usize>) -> Result<BTreeSet<usize>, Error> {
        let e = self.epsilon;
        let support = self.lp7(fwd, bwd)?;
        let forced: Vec<(usize, bool, f64)> = fwd
            .iter()
            .map(|&j| (j, true, e))
            .chain(bwd.iter().map(|&j| (j, false, e)))
            .filter(|(j, _, _)| support.contains(j))
            .collect();
        if forced.is_empty() {
            return Ok(BTreeSet::new());
        }
        self.lp9(&forced, penalized)
    }

    /// LP-9: the reactions of a solution where each `(j, forward, amount)`
    /// carries at least `amount` in its direction, with the least total flux
    /// through `penalized`.
    fn lp9(&mut self, forced: &[(usize, bool, f64)], penalized: &BTreeSet<usize>) -> Result<BTreeSet<usize>, Error> {
        let n = self.model.num_reactions();
        let saved: Vec<(f64, f64)> = forced.iter().map(|&(j, ..)| self.lp9.column_bounds(j)).collect();
        for &(j, forward, amount) in forced {
            let (lb, ub) = self.lp9.column_bounds(j);
            if forward {
                self.lp9.set_column_bounds(j, lb.max(amount), ub.max(amount));
            } else {
                self.lp9.set_column_bounds(j, lb.min(-amount), ub.min(-amount));
            }
        }
        let objective: Vec<(usize, f64)> = penalized.iter().map(|&j| (self.t[j], 1.0)).collect();
        self.lp9.set_column_objective(&objective, false);
        let sol = solve_feasible(&mut self.lp9);
        for (&(j, ..), (lb, ub)) in forced.iter().zip(saved) {
            self.lp9.set_column_bounds(j, lb, ub);
        }
        let sol = sol?;
        // every reaction the mode uses, however little: dropping a small but
        // necessary flux would leave the core unable to carry flux (the
        // paper scales LP-9 by 1e5 for the same effect)
        Ok((0..n).filter(|&j| sol.fluxes[j].abs() > TINY).collect())
    }

    /// The most `j` can carry in one direction, and the reactions active in
    /// that solution.
    fn max_flux(&mut self, j: usize, forward: bool) -> Result<(f64, BTreeSet<usize>), Error> {
        let n = self.model.num_reactions();
        self.lp9.set_column_objective(&[(j, 1.0)], forward);
        let sol = match solve_feasible(&mut self.lp9) {
            Ok(s) => s,
            Err(e) if e.is_unbounded() => return Ok((f64::INFINITY, [j].into())),
            Err(e) => return Err(e),
        };
        let reach = if forward { sol.fluxes[j] } else { -sol.fluxes[j] };
        let support = if reach > TINY { (0..n).filter(|&k| sol.fluxes[k].abs() > TINY).collect() } else { BTreeSet::new() };
        Ok((reach, support))
    }
}

/// Solves an LP that is feasible by construction (LP-7 and LP-9 always
/// have the plain flux distributions of the model). A verdict of
/// infeasibility is then numerical, typically from a warm start on a badly
/// scaled model, so it is retried from scratch.
fn solve_feasible(p: &mut FluxProblem) -> Result<crate::Solution, Error> {
    match p.solve() {
        Err(e) if e.is_infeasible() || matches!(e, Error::Solver(_)) => {
            p.clear_basis();
            p.solve()
        }
        r => r,
    }
}

/// Whether every flux being zero satisfies the bounds and constraints, as
/// FASTCC's and FASTCORE's LPs assume.
fn zero_feasible(m: &Model) -> bool {
    m.reactions.iter().all(|r| r.lower_bound <= 0.0 && r.upper_bound >= 0.0)
        && m.constraints.iter().all(|c| c.lower_bound <= 0.0 && c.upper_bound >= 0.0)
}
