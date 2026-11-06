//! Gap-filling: the fewest reactions from a universal database that make
//! the model's objective feasible (Reed et al. 2006; cobrapy's `gapfill`).
//!
//! ```no_run
//! # fn main() -> fluxome::Result<()> {
//! let model = fluxome::read("draft.xml")?;
//! let universal = fluxome::read("universal.json")?;
//! let fills = model.gapfill(&universal).growth(0.05).alternatives(3).run()?;
//! for (k, reactions) in fills.iter().enumerate() {
//!     println!("solution {}: {}", k + 1, reactions.join(", "));
//! }
//! # Ok(())
//! # }
//! ```
//!
//! The universal reactions are merged into a copy of the model, matching
//! metabolites by id, and each gets a binary indicator `y` with
//! `lb y <= v <= ub y`. The MILP minimizes `sum y` subject to the objective
//! reaching the requested value. Each alternative adds an integer cut that
//! excludes the solutions found so far.

use crate::analysis::problem_for;
use crate::{Error, Metabolite, Model, Reaction, Solver};

/// Gap-filling of a model; see [`Model::gapfill`].
#[must_use = "call .run() to solve"]
pub struct Gapfill<'a> {
    model: &'a Model,
    universal: &'a Model,
    growth: Option<f64>,
    alternatives: usize,
    exchanges: bool,
    solver: Option<Solver>,
}

impl Model {
    /// Finds the fewest reactions of `universal` to add so that the
    /// objective reaches `.growth(x)` (default: 1% of the objective's
    /// optimum with the whole database added). Returns one solution per
    /// `.alternatives(k)` (default 1), each a list of reaction ids.
    pub fn gapfill<'a>(&'a self, universal: &'a Model) -> Gapfill<'a> {
        Gapfill { model: self, universal, growth: None, alternatives: 1, exchanges: false, solver: None }
    }
}

impl Gapfill<'_> {
    /// The objective value to reach.
    pub fn growth(mut self, growth: f64) -> Self {
        self.growth = Some(growth);
        self
    }

    /// Number of different solutions to find (fewer if no more exist).
    pub fn alternatives(mut self, k: usize) -> Self {
        self.alternatives = k.max(1);
        self
    }

    /// Also allow an exchange reaction (`EX_<met>`) for every metabolite
    /// of the model, as candidates like the universal reactions.
    pub fn exchanges(mut self, exchanges: bool) -> Self {
        self.exchanges = exchanges;
        self
    }

    /// Solve with this solver instead of the default.
    pub fn solver(mut self, solver: Solver) -> Self {
        self.solver = Some(solver);
        self
    }

    pub fn run(self) -> Result<Vec<Vec<String>>, Error> {
        let (merged, candidates) = merge(self.model, self.universal, self.exchanges)?;
        let mut p = problem_for(&merged, self.solver)?;
        let objective = p.objective();
        if objective.is_empty() {
            return Err(Error::Model("the model has no objective".into()));
        }
        let maximize = p.maximizing();
        let target = match self.growth {
            Some(g) => g,
            None => {
                let best = match p.optimize() {
                    Ok(z) => z,
                    Err(e) if e.is_infeasible() => {
                        return Err(Error::Model("not even the whole database makes the model feasible".into()));
                    }
                    Err(e) => return Err(e),
                };
                if best.abs() < 1e-9 {
                    return Err(Error::Model("the objective can't carry flux even with the whole database".into()));
                }
                0.01 * best
            }
        };
        if maximize {
            p.add_row(&objective, target..)
        } else {
            p.add_row(&objective, ..=target)
        };
        if candidates.is_empty() {
            // nothing to add: either the model already reaches the target or no fill exists
            return match p.solve() {
                Ok(_) => Ok(vec![vec![]]),
                Err(e) if e.is_infeasible() => Err(Error::Model(format!(
                    "the universal model adds no new reactions, and the objective can't reach {target} without"
                ))),
                Err(e) => Err(e),
            };
        }
        // big-M from the bounds, with infinite bounds capped
        let mut indicators = Vec::with_capacity(candidates.len());
        for &j in &candidates {
            let (lb, ub) = p.column_bounds(j);
            let (lb, ub) = (lb.max(-1e4), ub.min(1e4));
            let y = p.add_column(0.0..=1.0, 0.0).index();
            p.set_integer(y, true);
            p.add_row(&[(j, 1.0), (y, -ub)], ..=0.0);
            p.add_row(&[(j, 1.0), (y, -lb)], 0.0..);
            indicators.push(y);
        }
        let cost: Vec<(usize, f64)> = indicators.iter().map(|&y| (y, 1.0)).collect();
        p.set_column_objective(&cost, false);
        let mut solutions = Vec::new();
        for _ in 0..self.alternatives {
            let sol = match p.solve() {
                Ok(s) => s,
                Err(e) if e.is_infeasible() && !solutions.is_empty() => break,
                Err(e) if e.is_infeasible() => {
                    return Err(Error::Model(format!("no set of database reactions lets the objective reach {target}")));
                }
                Err(e) => return Err(e),
            };
            let chosen: Vec<usize> = (0..candidates.len()).filter(|&k| sol.values[indicators[k]] > 0.5).collect();
            solutions.push(chosen.iter().map(|&k| merged.reactions[candidates[k]].id.clone()).collect());
            // exclude this set: sum of its indicators <= |set| - 1
            let cut: Vec<(usize, f64)> = chosen.iter().map(|&k| (indicators[k], 1.0)).collect();
            if cut.is_empty() {
                break;
            }
            p.add_row(&cut, ..=(cut.len() as f64 - 1.0));
        }
        Ok(solutions)
    }
}

/// The model plus every reaction of `universal` it lacks (by id), with
/// metabolites matched by id; returns the merged model and the indices of
/// the added reactions.
fn merge(model: &Model, universal: &Model, exchanges: bool) -> Result<(Model, Vec<usize>), Error> {
    let mut merged = model.clone();
    let mut candidates = Vec::new();
    for r in &universal.reactions {
        if merged.reaction_index(&r.id).is_some() {
            continue;
        }
        let mut metabolites = Vec::with_capacity(r.metabolites.len());
        for &(i, c) in &r.metabolites {
            let met = &universal.metabolites[i];
            let k = match merged.metabolite_index(&met.id) {
                Some(k) => k,
                None => merged.add_metabolite(Metabolite { annotation: met.annotation.clone(), ..met.clone() })?,
            };
            metabolites.push((k, c));
        }
        let reaction = Reaction {
            id: r.id.clone(),
            name: r.name.clone(),
            metabolites,
            lower_bound: r.lower_bound,
            upper_bound: r.upper_bound,
            subsystem: r.subsystem.clone(),
            annotation: r.annotation.clone(),
            ..Default::default()
        };
        candidates.push(merged.add_reaction(reaction)?);
    }
    if exchanges {
        for i in 0..model.num_metabolites() {
            let id = format!("EX_{}", model.metabolites[i].id);
            if merged.reaction_index(&id).is_none() {
                let reaction = Reaction {
                    id,
                    metabolites: vec![(i, -1.0)],
                    lower_bound: -1000.0,
                    upper_bound: 1000.0,
                    ..Default::default()
                };
                candidates.push(merged.add_reaction(reaction)?);
            }
        }
    }
    Ok((merged, candidates))
}
