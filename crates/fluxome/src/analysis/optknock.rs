//! OptKnock (Burgard, Pharkya & Maranas 2003): reaction knockouts that
//! couple a product to growth.
//!
//! ```no_run
//! # fn main() -> fluxome::Result<()> {
//! let model = fluxome::read("e_coli_core.json")?;
//! let design = model.optknock("EX_succ_e").max_knockouts(2).min_growth(0.1).run()?;
//! println!("knock out {:?}: growth {}, succinate {}", design.knockouts, design.growth, design.production);
//! # Ok(())
//! # }
//! ```
//!
//! OptKnock is a bilevel problem: the engineer picks knockouts to maximize
//! the product, and the cell then maximizes its growth. Strong duality turns
//! the cell's LP into constraints: its primal, its dual, and the equality of
//! their objectives. That gives one MILP. Each candidate reaction gets a
//! binary `y` (1 = kept) that scales its bounds; the products of `y` with the
//! dual variables of those bounds are linearized with big-M rows.
//!
//! Like the original, the design is optimistic: among the fluxes of maximal
//! growth, the cell is assumed to make the most product. The result
//! therefore also reports the guaranteed production, the least product at
//! maximal growth, from an FVA of the mutant.

use crate::analysis::problem_for;
use crate::ids::Key;
use crate::{Error, Model, Solver};

/// OptKnock of a model; see [`Model::optknock`].
#[must_use = "call .run() to solve"]
pub struct OptKnock<'a> {
    model: &'a Model,
    target: Result<usize, Error>,
    candidates: Option<Result<Vec<usize>, Error>>,
    max_knockouts: usize,
    min_growth: f64,
    big_m: f64,
    solver: Option<Solver>,
}

/// An OptKnock design.
#[derive(Debug, Clone, PartialEq)]
pub struct Design {
    /// Ids of the reactions to knock out.
    pub knockouts: Vec<String>,
    /// The mutant's maximal growth (its objective's optimum).
    pub growth: f64,
    /// The most product at maximal growth (what OptKnock maximizes).
    pub production: f64,
    /// The least product at maximal growth: what the design guarantees.
    pub guaranteed: f64,
}

impl Model {
    /// OptKnock: up to `.max_knockouts(k)` (default 1) reaction knockouts
    /// that maximize the flux of `target` when the cell maximizes its
    /// objective. See the [module docs](crate::analysis::optknock).
    pub fn optknock(&self, target: impl Key) -> OptKnock<'_> {
        OptKnock {
            model: self,
            target: self.require_reaction(target),
            candidates: None,
            max_knockouts: 1,
            min_growth: 0.0,
            big_m: 1000.0,
            solver: None,
        }
    }
}

impl OptKnock<'_> {
    /// Reactions that may be knocked out (default: internal reactions with a
    /// gene rule that aren't essential).
    pub fn candidates<K: Key>(mut self, reactions: impl IntoIterator<Item = K>) -> Self {
        self.candidates = Some(reactions.into_iter().map(|r| self.model.require_reaction(r)).collect());
        self
    }

    /// The most knockouts (default 1).
    pub fn max_knockouts(mut self, k: usize) -> Self {
        self.max_knockouts = k;
        self
    }

    /// The least growth the mutant must keep (default 0).
    pub fn min_growth(mut self, growth: f64) -> Self {
        self.min_growth = growth;
        self
    }

    /// The bound on dual variables used to linearize (default 1000).
    pub fn big_m(mut self, m: f64) -> Self {
        self.big_m = m;
        self
    }

    /// Solve with this solver instead of the default.
    pub fn solver(mut self, solver: Solver) -> Self {
        self.solver = Some(solver);
        self
    }

    pub fn run(self) -> Result<Design, Error> {
        let m = self.model;
        let target = self.target?;
        if !m.constraints.is_empty() {
            return Err(Error::Model("OptKnock doesn't support models with extra constraints yet".into()));
        }
        let objective: Vec<(usize, f64)> = m
            .reactions
            .iter()
            .enumerate()
            .filter(|(_, r)| r.objective_coefficient != 0.0)
            .map(|(j, r)| (j, r.objective_coefficient))
            .collect();
        if objective.is_empty() || !m.maximize {
            return Err(Error::Model("OptKnock needs a maximized objective (the cell's growth)".into()));
        }
        let candidates = match self.candidates {
            Some(c) => c?,
            None => default_candidates(m, &objective, self.solver)?,
        };
        let n = m.num_reactions();
        let mut is_candidate = vec![false; n];
        for &j in &candidates {
            is_candidate[j] = true;
        }
        let big = self.big_m;
        let finite = |b: f64| b.is_finite();

        // primal: the model's own rows and columns, v
        let mut p = problem_for(m, self.solver)?;
        // dual: lambda per metabolite (free), alpha/beta per reaction (>= 0)
        // for the lower/upper bounds, with S^T lambda - alpha + beta = c
        let lambda: Vec<usize> = (0..m.num_metabolites()).map(|_| p.add_column(-big..=big, 0.0).index()).collect();
        let mut alpha = vec![usize::MAX; n];
        let mut beta = vec![usize::MAX; n];
        for (j, r) in m.reactions.iter().enumerate() {
            // a bound that can't bind has a zero dual
            alpha[j] = p.add_column(0.0..=if finite(r.lower_bound) { big } else { 0.0 }, 0.0).index();
            beta[j] = p.add_column(0.0..=if finite(r.upper_bound) { big } else { 0.0 }, 0.0).index();
        }
        let mut c = vec![0.0; n];
        for &(j, cj) in &objective {
            c[j] = cj;
        }
        for (j, r) in m.reactions.iter().enumerate() {
            let mut terms: Vec<(usize, f64)> = r.metabolites.iter().map(|&(i, s)| (lambda[i], s)).collect();
            terms.push((alpha[j], -1.0));
            terms.push((beta[j], 1.0));
            p.add_row(&terms, c[j]);
        }
        // knockouts: y = 1 keeps a candidate; its bounds scale with y
        let mut y = vec![usize::MAX; n];
        for &j in &candidates {
            let col = p.add_column(0.0..=1.0, 0.0).index();
            p.set_integer(col, true);
            y[j] = col;
            let r = &m.reactions[j];
            // v <= ub y and v >= lb y
            p.add_row(&[(j, 1.0), (col, -r.upper_bound.min(big))], ..=0.0);
            p.add_row(&[(j, 1.0), (col, -r.lower_bound.max(-big))], 0.0..);
        }
        // at most k knockouts: sum (1 - y) <= k
        let ys: Vec<(usize, f64)> = candidates.iter().map(|&j| (y[j], 1.0)).collect();
        p.add_row(&ys, (candidates.len() as f64 - self.max_knockouts as f64)..);
        // strong duality: c^T v = sum ub y beta - sum lb y alpha; for a
        // candidate the products y beta and y alpha become columns pb, pa
        let mut duality: Vec<(usize, f64)> = objective.clone();
        for (j, r) in m.reactions.iter().enumerate() {
            let (lb, ub) = (r.lower_bound, r.upper_bound);
            if !is_candidate[j] {
                if finite(ub) && ub != 0.0 {
                    duality.push((beta[j], -ub));
                }
                if finite(lb) && lb != 0.0 {
                    duality.push((alpha[j], lb));
                }
                continue;
            }
            for (dual, bound) in [(beta[j], ub), (alpha[j], lb)] {
                if !finite(bound) || bound == 0.0 {
                    continue;
                }
                // q = y * dual: q <= M y, q <= dual, q >= dual - M (1 - y)
                let q = p.add_column(0.0..=big, 0.0).index();
                p.add_row(&[(q, 1.0), (y[j], -big)], ..=0.0);
                p.add_row(&[(q, 1.0), (dual, -1.0)], ..=0.0);
                p.add_row(&[(q, 1.0), (dual, -1.0), (y[j], -big)], -big..);
                // beta terms enter as -ub q, alpha terms as +lb q
                duality.push((q, if dual == beta[j] { -bound } else { bound }));
            }
        }
        p.add_row(&duality, 0.0);
        if self.min_growth > 0.0 {
            p.add_row(&objective, self.min_growth..);
        }
        // the product, then (by a tiny reward for every kept reaction) the
        // fewest knockouts among designs that make as much
        let mut goal = vec![(target, 1.0)];
        goal.extend(candidates.iter().map(|&j| (y[j], 1e-6)));
        p.set_column_objective(&goal, true);
        let sol = p.solve()?;
        let knockouts: Vec<usize> = candidates.iter().copied().filter(|&j| sol.values[y[j]] < 0.5).collect();

        // check the design on the mutant itself
        let mutant = m.without_reactions(knockouts.iter().copied())?;
        let mut q = problem_for(&mutant, self.solver)?;
        let growth = q.optimize()?;
        q.add_row(&objective, growth - 1e-9 * growth.abs().max(1.0)..);
        q.set_column_objective(&[(target, 1.0)], true);
        let production = q.optimize()?;
        q.set_column_objective(&[(target, 1.0)], false);
        let guaranteed = q.optimize()?;
        Ok(Design { knockouts: knockouts.iter().map(|&j| m.reactions[j].id.clone()).collect(), growth, production, guaranteed })
    }
}

/// Internal reactions with a gene rule whose deletion keeps some growth.
fn default_candidates(m: &Model, objective: &[(usize, f64)], solver: Option<Solver>) -> Result<Vec<usize>, Error> {
    let mut scan = m.deletions().reactions();
    if let Some(s) = solver {
        scan = scan.solver(s);
    }
    let result = scan.run()?;
    Ok((0..m.num_reactions())
        .filter(|&j| {
            let r = &m.reactions[j];
            !r.is_boundary() && r.gpr.is_some() && !objective.iter().any(|&(o, _)| o == j)
        })
        .filter(|&j| !result.deletions[j].is_lethal(0.01))
        .collect())
}
