//! Gene and reaction deletions: the optimum of the model's objective with the
//! deleted reactions' fluxes fixed to 0. A gene deletion removes every
//! reaction whose rule fails without the gene.
//!
//! Only deletions that remove a reaction carrying flux in the parsimonious
//! wild-type solution need an LP; for the others the optimum is unchanged.

use std::fmt;

use crate::analysis::moma::{model_objective, moma_problem, room_problem};
use crate::analysis::pfba::pfba_on;
use crate::analysis::{objective_or_infeasible, par_map, problem_for};
use crate::ids::Key;
use crate::{Error, FluxProblem, Model, Solver};

/// How a deletion's phenotype is predicted.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Phenotype {
    Optimal,
    Moma,
    Room,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Target {
    Genes,
    Reactions,
}

/// A deletion scan of a model; see [`Model::deletions`].
#[must_use = "call .run() to solve"]
pub struct Deletions<'a> {
    model: &'a Model,
    target: Target,
    only: Option<Vec<Box<dyn Key + 'a>>>,
    pairs: bool,
    phenotype: Phenotype,
    solver: Option<Solver>,
}

impl Model {
    /// Deletes each gene in turn and re-optimizes:
    /// `model.deletions().run()?`. Switch to reactions with `.reactions()`,
    /// restrict the scan with `.only(["b1779", "b4025"])`, and delete every
    /// pair instead of single ones with `.pairs()`.
    pub fn deletions(&self) -> Deletions<'_> {
        Deletions { model: self, target: Target::Genes, only: None, pairs: false, phenotype: Phenotype::Optimal, solver: None }
    }
}

impl<'a> Deletions<'a> {
    /// Delete genes (the default).
    pub fn genes(mut self) -> Self {
        self.target = Target::Genes;
        self
    }

    /// Delete reactions instead of genes.
    pub fn reactions(mut self) -> Self {
        self.target = Target::Reactions;
        self
    }

    /// Delete only these genes or reactions (ids or indices).
    pub fn only<K: Key + 'a>(mut self, items: impl IntoIterator<Item = K>) -> Self {
        self.only = Some(items.into_iter().map(|k| Box::new(k) as Box<dyn Key + 'a>).collect());
        self
    }

    /// Delete every unordered pair instead of one at a time.
    pub fn pairs(mut self) -> Self {
        self.pairs = true;
        self
    }

    /// Predict each mutant with [linear MOMA](Model::moma) instead of FBA:
    /// the objective's value at the fluxes closest to the wild type's pFBA
    /// solution.
    pub fn moma(mut self) -> Self {
        self.phenotype = Phenotype::Moma;
        self
    }

    /// Predict each mutant with [ROOM](Model::room) (a MILP per deletion).
    pub fn room(mut self) -> Self {
        self.phenotype = Phenotype::Room;
        self
    }

    /// Solve with this solver instead of the default.
    pub fn solver(mut self, solver: Solver) -> Self {
        self.solver = Some(solver);
        self
    }

    pub fn run(self) -> Result<DeletionResult, Error> {
        let m = self.model;
        let ids = match self.target {
            Target::Genes => m.gene_ids(),
            Target::Reactions => m.reaction_ids(),
        };
        let items: Vec<usize> = match &self.only {
            Some(keys) => keys.iter().map(|k| k.resolve(ids)).collect::<Result<_, _>>()?,
            None => (0..ids.len()).collect(),
        };
        let sets: Vec<Vec<usize>> = if self.pairs {
            let mut out = Vec::new();
            for (a, &x) in items.iter().enumerate() {
                for &y in &items[a + 1..] {
                    out.push(vec![x, y]);
                }
            }
            out
        } else {
            items.iter().map(|&x| vec![x]).collect()
        };

        let mut p = problem_for(m, self.solver)?;
        let wild_type = p.optimize()?;
        // a deletion that only removes reactions without flux in some
        // optimal solution keeps the optimum; the parsimonious solution has
        // the fewest active reactions, so it settles the most deletions
        let mut parsimonious = p.clone();
        let active = pfba_on(&mut parsimonious, wild_type, 1.0)?.fluxes;
        let target = self.target;
        let phenotype = self.phenotype;
        let p = match phenotype {
            Phenotype::Optimal => p,
            Phenotype::Moma => moma_problem(m, &active, self.solver)?,
            Phenotype::Room => room_problem(m, &active, 0.03, 0.001, false, self.solver)?,
        };
        let objectives = par_map(&p, &sets, |p, set| {
            let reactions = match target {
                Target::Genes => m.reactions_disabled_by(set),
                Target::Reactions => set.clone(),
            };
            if reactions.iter().all(|&j| active[j].abs() <= 1e-9) {
                // the wild type's fluxes stay feasible (and, for MOMA and
                // ROOM, at distance 0)
                return Ok(Some(wild_type));
            }
            match phenotype {
                Phenotype::Optimal => blocked_optimum(p, &reactions),
                _ => blocked(p, &reactions, |p| match p.solve() {
                    Ok(sol) => Ok(Some(model_objective(m, &sol.fluxes))),
                    Err(e) if e.is_infeasible() => Ok(None),
                    Err(e) => Err(e),
                }),
            }
        });
        let deletions = sets
            .into_iter()
            .zip(objectives)
            .map(|(indices, objective)| {
                let objective = objective?;
                Ok(Deletion {
                    ids: indices.iter().map(|&i| ids.id(i).to_string()).collect(),
                    indices,
                    objective,
                    relative: objective.map(|z| if wild_type == 0.0 { f64::NAN } else { z / wild_type }),
                })
            })
            .collect::<Result<_, Error>>()?;
        Ok(DeletionResult { wild_type, deletions })
    }
}

/// Optimum with `reactions` blocked, restoring their bounds afterwards.
fn blocked_optimum(p: &mut FluxProblem, reactions: &[usize]) -> Result<Option<f64>, Error> {
    blocked(p, reactions, objective_or_infeasible)
}

/// `f` of the problem with `reactions` blocked, restoring their bounds
/// afterwards.
fn blocked<T>(p: &mut FluxProblem, reactions: &[usize], f: impl FnOnce(&mut FluxProblem) -> T) -> T {
    let saved: Vec<(f64, f64)> = reactions.iter().map(|&j| p.column_bounds(j)).collect();
    for &j in reactions {
        p.set_column_bounds(j, 0.0, 0.0);
    }
    let z = f(p);
    for (&j, (lb, ub)) in reactions.iter().zip(saved) {
        p.set_column_bounds(j, lb, ub);
    }
    z
}

/// One deletion and its outcome.
#[derive(Debug, Clone, PartialEq)]
pub struct Deletion {
    /// Ids of the deleted genes or reactions.
    pub ids: Vec<String>,
    /// Their indices in the model.
    pub indices: Vec<usize>,
    /// The optimum afterwards; `None` if no feasible flux remains.
    pub objective: Option<f64>,
    /// `objective` as a fraction of the wild type's.
    pub relative: Option<f64>,
}

impl Deletion {
    /// Whether the objective falls below `threshold` times the wild type's
    /// (or the problem becomes infeasible).
    pub fn is_lethal(&self, threshold: f64) -> bool {
        self.relative.is_none_or(|r| r.abs() < threshold)
    }
}

impl fmt::Display for Deletion {
    /// The deleted ids, joined by `+`: `b3916+b1723`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.ids.join("+"))
    }
}

/// The deletions of a scan, in order, with the wild type's optimum.
#[derive(Debug, Clone)]
pub struct DeletionResult {
    pub wild_type: f64,
    pub deletions: Vec<Deletion>,
}

impl DeletionResult {
    pub fn iter(&self) -> std::slice::Iter<'_, Deletion> {
        self.deletions.iter()
    }

    pub fn len(&self) -> usize {
        self.deletions.len()
    }

    pub fn is_empty(&self) -> bool {
        self.deletions.is_empty()
    }

    /// The deletion of a single gene or reaction, by id.
    pub fn get(&self, id: &str) -> Option<&Deletion> {
        self.deletions.iter().find(|d| d.ids.len() == 1 && d.ids[0] == id)
    }

    /// The deletions that leave the objective below `threshold` times the
    /// wild type's, or make the problem infeasible.
    pub fn lethal(&self, threshold: f64) -> impl Iterator<Item = &Deletion> {
        self.deletions.iter().filter(move |d| d.is_lethal(threshold))
    }
}

impl<'r> IntoIterator for &'r DeletionResult {
    type Item = &'r Deletion;
    type IntoIter = std::slice::Iter<'r, Deletion>;

    fn into_iter(self) -> Self::IntoIter {
        self.deletions.iter()
    }
}
