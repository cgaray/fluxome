//! Knockout phenotypes that stay close to the wild type, rather than
//! optimal: linear MOMA (Segrè et al. 2002, with the 1-norm) and ROOM
//! (Shlomi et al. 2005).
//!
//! ```no_run
//! # fn main() -> fluxome::Result<()> {
//! let model = fluxome::read("e_coli_core.json")?;
//! let wild_type = model.pfba().run()?;
//! let mutant = model.without_genes(["b1779"])?;
//! let moma = mutant.moma(&wild_type).run()?;
//! let room = mutant.room(&wild_type).run()?;
//! println!("growth: MOMA {}, ROOM {}", moma.objective, room.objective);
//! # Ok(())
//! # }
//! ```
//!
//! Both give a [`Solution`] whose `objective` is the model's objective at the
//! predicted fluxes, as for pFBA.

use crate::analysis::problem_for;
use crate::ids::Key;
use crate::{Error, FluxProblem, Model, Solution, Solver};

impl Model {
    /// A copy of the model without these genes: every reaction whose rule
    /// fails without them is blocked (bounds 0).
    pub fn without_genes<K: Key>(&self, genes: impl IntoIterator<Item = K>) -> Result<Model, Error> {
        let genes: Vec<usize> = genes.into_iter().map(|g| self.require_gene(g)).collect::<Result<_, _>>()?;
        let mut m = self.clone();
        for j in self.reactions_disabled_by(&genes) {
            m.reactions[j].lower_bound = 0.0;
            m.reactions[j].upper_bound = 0.0;
        }
        Ok(m)
    }

    /// A copy of the model with these reactions blocked (bounds 0).
    pub fn without_reactions<K: Key>(&self, reactions: impl IntoIterator<Item = K>) -> Result<Model, Error> {
        let mut m = self.clone();
        for r in reactions {
            let j = self.require_reaction(r)?;
            m.reactions[j].lower_bound = 0.0;
            m.reactions[j].upper_bound = 0.0;
        }
        Ok(m)
    }

    /// A copy of the model with these genes and reactions knocked out:
    /// each id names a gene (see [`Model::without_genes`]) or a reaction
    /// (see [`Model::without_reactions`]). An id that names both is an
    /// error.
    pub fn without<S: AsRef<str>>(&self, ids: impl IntoIterator<Item = S>) -> Result<Model, Error> {
        let (mut genes, mut reactions) = (Vec::new(), Vec::new());
        for id in ids {
            let id = id.as_ref();
            match (self.require_gene(id), self.require_reaction(id)) {
                (Ok(_), Ok(_)) => return Err(Error::Model(format!("{id:?} is both a gene and a reaction"))),
                (Ok(g), Err(_)) => genes.push(g),
                (Err(_), Ok(j)) => reactions.push(j),
                (Err(a), Err(b)) => {
                    let suggestion = [a, b].into_iter().find_map(|e| match e {
                        Error::NotFound { suggestion, .. } => suggestion,
                        _ => None,
                    });
                    return Err(Error::NotFound { kind: "gene or reaction", id: id.to_string(), suggestion });
                }
            }
        }
        self.without_genes(genes)?.without_reactions(reactions)
    }

    /// Linear MOMA: the fluxes closest to `reference` (usually the wild
    /// type's pFBA solution) in the 1-norm, `min sum |v - w|`. Assumes that
    /// a mutant first stays as close as it can to the wild type's
    /// metabolism; better than FBA for the immediate response to a
    /// knockout.
    pub fn moma<'a>(&'a self, reference: &'a Solution) -> Moma<'a> {
        Moma { model: self, reference, solver: None }
    }

    /// ROOM: the fluxes with the fewest significant changes from
    /// `reference`. A flux changes significantly if it leaves
    /// `w ± (delta |w| + epsilon)`. This is a MILP; `.linear()` solves its
    /// LP relaxation instead.
    pub fn room<'a>(&'a self, reference: &'a Solution) -> Room<'a> {
        Room { model: self, reference, delta: 0.03, epsilon: 0.001, linear: false, solver: None }
    }
}

/// Linear MOMA; see [`Model::moma`].
#[must_use = "call .run() to solve"]
pub struct Moma<'a> {
    model: &'a Model,
    reference: &'a Solution,
    solver: Option<Solver>,
}

impl Moma<'_> {
    /// Solve with this solver instead of the default.
    pub fn solver(mut self, solver: Solver) -> Self {
        self.solver = Some(solver);
        self
    }

    pub fn run(self) -> Result<Solution, Error> {
        let reference = reference_fluxes(self.model, self.reference)?;
        let mut p = moma_problem(self.model, &reference, self.solver)?;
        solve_near(self.model, &mut p)
    }
}

/// ROOM; see [`Model::room`].
#[must_use = "call .run() to solve"]
pub struct Room<'a> {
    model: &'a Model,
    reference: &'a Solution,
    delta: f64,
    epsilon: f64,
    linear: bool,
    solver: Option<Solver>,
}

impl Room<'_> {
    /// Relative tolerance of an unchanged flux (default 0.03).
    pub fn delta(mut self, delta: f64) -> Self {
        self.delta = delta;
        self
    }

    /// Absolute tolerance of an unchanged flux (default 0.001).
    pub fn epsilon(mut self, epsilon: f64) -> Self {
        self.epsilon = epsilon;
        self
    }

    /// Solve the LP relaxation instead of the MILP: much faster, but an
    /// approximation.
    pub fn linear(mut self) -> Self {
        self.linear = true;
        self
    }

    /// Solve with this solver instead of the default.
    pub fn solver(mut self, solver: Solver) -> Self {
        self.solver = Some(solver);
        self
    }

    pub fn run(self) -> Result<Solution, Error> {
        for (name, x) in [("delta", self.delta), ("epsilon", self.epsilon)] {
            if !(x >= 0.0 && x.is_finite()) {
                return Err(Error::Model(format!("ROOM {name} {x} must be a non-negative number")));
            }
        }
        let reference = reference_fluxes(self.model, self.reference)?;
        let mut p = room_problem(self.model, &reference, self.delta, self.epsilon, self.linear, self.solver)?;
        let sol = solve_near(self.model, &mut p)?;
        if self.linear {
            return Ok(sol);
        }
        // A MILP solver accepts an indicator within its integrality
        // tolerance of 0 or 1, and through the big-M rows even 1e-6 lets an
        // "unchanged" flux move by about 1e-3. Fix the rounded indicators
        // and re-solve the LP, so the fluxes honor the windows exactly.
        let n = self.model.num_reactions();
        for (y, v) in sol.values.iter().enumerate().take(2 * n).skip(n) {
            let v = v.round();
            p.set_integer(y, false);
            p.set_column_bounds(y, v, v);
        }
        match solve_near(self.model, &mut p) {
            Ok(exact) => Ok(exact),
            // rounding made it infeasible: the MILP's answer is the best we have
            Err(e) if e.is_infeasible() => Ok(sol),
            Err(e) => Err(e),
        }
    }
}

fn reference_fluxes(model: &Model, reference: &Solution) -> Result<Vec<f64>, Error> {
    if reference.fluxes.len() != model.num_reactions() {
        return Err(Error::Model(format!(
            "the reference solution has {} fluxes, the model {} reactions",
            reference.fluxes.len(),
            model.num_reactions()
        )));
    }
    Ok(reference.fluxes.clone())
}

/// Solves a MOMA or ROOM problem and reports the model's objective.
pub(crate) fn solve_near(model: &Model, p: &mut FluxProblem) -> Result<Solution, Error> {
    let mut sol = p.solve()?;
    sol.objective = model_objective(model, &sol.fluxes);
    Ok(sol)
}

pub(crate) fn model_objective(model: &Model, fluxes: &[f64]) -> f64 {
    model.reactions.iter().zip(fluxes).map(|(r, v)| r.objective_coefficient * v).sum()
}

/// `min sum d_j` with `d_j >= |v_j - w_j|`, as two rows per reaction.
pub(crate) fn moma_problem(model: &Model, w: &[f64], solver: Option<Solver>) -> Result<FluxProblem, Error> {
    let mut p = problem_for(model, solver)?;
    let mut objective = Vec::with_capacity(w.len());
    for (j, &wj) in w.iter().enumerate() {
        let d = p.add_column(0.0.., 0.0).index();
        p.add_row(&[(j, 1.0), (d, -1.0)], ..=wj);
        p.add_row(&[(j, 1.0), (d, 1.0)], wj..);
        objective.push((d, 1.0));
    }
    p.set_column_objective(&objective, false);
    Ok(p)
}

/// Shlomi et al.'s MILP: `min sum y_j` with `y_j = 0` forcing
/// `v_j in [w_l, w_u]` through big-M rows built from the flux bounds.
pub(crate) fn room_problem(
    model: &Model,
    w: &[f64],
    delta: f64,
    epsilon: f64,
    linear: bool,
    solver: Option<Solver>,
) -> Result<FluxProblem, Error> {
    let mut p = problem_for(model, solver)?;
    let mut objective = Vec::with_capacity(w.len());
    // infinite bounds get a finite big-M, far beyond any realistic flux
    let big = |b: f64| b.clamp(-1e6, 1e6);
    for (j, &wj) in w.iter().enumerate() {
        let (lb, ub) = (big(model.reactions[j].lower_bound), big(model.reactions[j].upper_bound));
        let (lo, hi) = (wj - delta * wj.abs() - epsilon, wj + delta * wj.abs() + epsilon);
        let y = p.add_column(0.0..=1.0, 0.0).index();
        if !linear {
            p.set_integer(y, true);
        }
        // v - y (ub - hi) <= hi  and  v - y (lb - lo) >= lo
        p.add_row(&[(j, 1.0), (y, -(ub - hi).max(0.0))], ..=hi);
        p.add_row(&[(j, 1.0), (y, -(lb - lo).min(0.0))], lo..);
        objective.push((y, 1.0));
    }
    p.set_column_objective(&objective, false);
    Ok(p)
}
