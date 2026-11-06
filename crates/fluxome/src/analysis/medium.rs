//! Minimal media: the smallest set of uptakes that still allows growth.
//!
//! ```no_run
//! # fn main() -> fluxome::Result<()> {
//! let model = fluxome::read("e_coli_core.json")?;
//! let least_flux = model.minimal_medium().growth(0.1).run()?;
//! println!("total uptake {:.2}: {:?}", least_flux.total(), least_flux.ids());
//! let fewest = model.minimal_medium().minimize_components().run()?;
//! let alternatives = model.minimal_medium().alternatives(5)?;
//! # Ok(())
//! # }
//! ```
//!
//! An exchange is a boundary reaction (one metabolite) of the external
//! compartment that isn't a demand or sink; its import direction is the one
//! that adds the metabolite: the negative direction for BiGG's `A_e <=>`,
//! the positive one for `<=> A_e`. Only the exchanges' current bounds are
//! available, so the medium is chosen from what the model allows.
//!
//! - **Least total uptake** (default), an LP: minimize the sum of import
//!   fluxes with the objective at least `growth`.
//! - **Fewest components** (`.minimize_components()`), a MILP: a binary
//!   indicator per importable exchange, `import <= M y`, and minimize the
//!   sum of the indicators. Among the media with that many components,
//!   the one with the least total uptake is reported. Alternatives with
//!   the same number of components exclude each medium found with an
//!   integer cut, `sum of its y <= size - 1`.

use std::ops::Index;

use crate::analysis::{par_map, problem_for};
use crate::ids::{Ids, Key};
use crate::{Error, FluxProblem, Model, Solver};

/// Import fluxes below this are not part of the medium.
const TOLERANCE: f64 = 1e-7;
/// Import fluxes above this are real, if tiny (the trace elements of
/// iML1515 go down to 1e-6); below it, rounding errors.
const TRACE: f64 = 1e-9;

/// A minimal medium search; see [`Model::minimal_medium`].
#[must_use = "call .run() to solve"]
pub struct MinimalMedium<'a> {
    model: &'a Model,
    growth: f64,
    components: bool,
    solver: Option<Solver>,
}

impl Model {
    /// The model's exchange reactions: boundary reactions of the external
    /// compartment (the one most boundary reactions are in), without
    /// demands and sinks (by SBO term, or ids starting `DM_`, `SK_` or
    /// `sink_`).
    pub fn exchanges(&self) -> Vec<usize> {
        let compartment = |j: usize| self.metabolites[self.reactions[j].metabolites[0].0].compartment.as_str();
        let boundary: Vec<usize> = (0..self.num_reactions()).filter(|&j| self.reactions[j].is_boundary()).collect();
        let mut counts: Vec<(&str, usize)> = Vec::new();
        for &j in &boundary {
            match counts.iter_mut().find(|(c, _)| *c == compartment(j)) {
                Some((_, n)) => *n += 1,
                None => counts.push((compartment(j), 1)),
            }
        }
        // the most boundary reactions; on a tie, the one named like "e"
        let external = counts.iter().max_by_key(|(c, n)| (*n, *c == "e")).map(|(c, _)| *c);
        boundary
            .into_iter()
            .filter(|&j| {
                let r = &self.reactions[j];
                let sbo = r.annotation.get("sbo").is_some_and(|v| v.iter().any(|t| t == "SBO:0000628" || t == "SBO:0000632"));
                let id = r.id.to_ascii_lowercase();
                let named = ["dm_", "sk_", "sink_", "sn_"].iter().any(|p| id.starts_with(p));
                Some(compartment(j)) == external && !sbo && !named
            })
            .collect()
    }

    /// The minimal medium that keeps the objective at least `.growth(..)`
    /// (default 0.1): the least total uptake flux, or with
    /// `.minimize_components()` the fewest uptakes.
    pub fn minimal_medium(&self) -> MinimalMedium<'_> {
        MinimalMedium { model: self, growth: 0.1, components: false, solver: None }
    }
}

impl MinimalMedium<'_> {
    /// The least objective value (growth rate) the medium must allow
    /// (default 0.1).
    pub fn growth(mut self, growth: f64) -> Self {
        self.growth = growth;
        self
    }

    /// Minimize the number of uptakes instead of the total uptake flux; a
    /// MILP.
    pub fn minimize_components(mut self) -> Self {
        self.components = true;
        self
    }

    /// Solve with this solver instead of the default.
    pub fn solver(mut self, solver: Solver) -> Self {
        self.solver = Some(solver);
        self
    }

    /// Solves; an error if no medium allows the growth rate.
    pub fn run(self) -> Result<Medium, Error> {
        let components = self.components;
        let mut search = Search::new(self.model, self.growth, components, self.solver)?;
        if components { search.fewest() } else { search.least_flux() }
    }

    /// Up to `k` alternative media with the fewest uptakes (all with the
    /// same number of components), each found after excluding the earlier
    /// ones with an integer cut. Implies `.minimize_components()`.
    pub fn alternatives(self, k: usize) -> Result<Vec<Medium>, Error> {
        let mut search = Search::new(self.model, self.growth, true, self.solver)?;
        let mut media: Vec<Medium> = Vec::with_capacity(k);
        let mut size = None;
        for _ in 0..k {
            let medium = match search.fewest() {
                Ok(m) => m,
                Err(e) if e.is_infeasible() && !media.is_empty() => break,
                Err(e) => return Err(e),
            };
            if *size.get_or_insert(search.chosen.len()) < search.chosen.len() {
                break;
            }
            search.exclude_last();
            media.push(medium);
        }
        Ok(media)
    }
}

/// An importable exchange: its column, import direction (`v` imports when
/// `direction * v > 0`), and its indicator column in the MILP.
struct Import {
    j: usize,
    direction: f64,
    indicator: Option<usize>,
}

/// The LP or MILP of a minimal medium search.
struct Search<'a> {
    model: &'a Model,
    p: FluxProblem,
    imports: Vec<Import>,
    /// The total import flux, over reactions and added columns.
    total: Vec<(usize, f64)>,
    /// The indicators of the last medium with the fewest imports.
    chosen: Vec<usize>,
}

impl<'a> Search<'a> {
    fn new(model: &'a Model, growth: f64, components: bool, solver: Option<Solver>) -> Result<Search<'a>, Error> {
        if !growth.is_finite() {
            return Err(Error::Model(format!("growth {growth} is not finite")));
        }
        let mut p = problem_for(model, solver)?;
        let objective = p.objective();
        if objective.is_empty() {
            return Err(Error::Model("the model has no objective to keep".into()));
        }
        let bounds = if p.maximizing() { (growth, f64::INFINITY) } else { (f64::NEG_INFINITY, growth) };
        p.add_row(&objective, bounds);
        let mut imports = Vec::new();
        let mut total = Vec::new();
        for j in model.exchanges() {
            let r = &model.reactions[j];
            let direction = r.metabolites[0].1.signum();
            let (lb, ub) = (r.lower_bound, r.upper_bound);
            let (import, export) = if direction > 0.0 { (ub, -lb) } else { (-lb, ub) };
            if import <= 0.0 {
                continue;
            }
            if export > 0.0 {
                // import = max(0, direction * v), as u >= direction * v, u >= 0
                let u = p.add_column(0.0.., 0.0).index();
                p.add_row(&[(u, 1.0), (j, -direction)], 0.0..);
                total.push((u, 1.0));
            } else {
                total.push((j, direction));
            }
            imports.push(Import { j, direction, indicator: None });
        }
        if components {
            add_indicators(model, &mut p, &mut imports)?;
        }
        Ok(Search { model, p, imports, total, chosen: Vec::new() })
    }

    /// The medium with the least total import.
    fn least_flux(&mut self) -> Result<Medium, Error> {
        self.p.set_column_objective(&self.total, false);
        let sol = self.p.solve()?;
        let uptakes = self.imports.iter().map(|i| (i.j, i.direction * sol.fluxes[i.j])).filter(|&(_, v)| v > TOLERANCE).collect();
        Ok(Medium { uptakes, ids: self.model.reaction_ids().clone() })
    }

    /// The medium with the fewest imports, and among those the least total
    /// import.
    ///
    /// An indicator within the solver's integrality tolerance of 0 still
    /// allows `tolerance * M` of import, so a MILP optimum may use a
    /// component it doesn't count. Such a solution gives two candidates:
    /// the medium of every component that imports anything, and a MILP
    /// re-solved with the uncounted components exactly off (bound 0), which
    /// may need the same treatment. The smallest feasible medium wins.
    fn fewest(&mut self) -> Result<Medium, Error> {
        let indicators: Vec<usize> = self.imports.iter().filter_map(|i| i.indicator).collect();
        let objective: Vec<(usize, f64)> = indicators.iter().map(|&y| (y, 1.0)).collect();
        let mut off: Vec<usize> = Vec::new();
        let mut best: Option<(Medium, Vec<usize>)> = None;
        let mut error = None;
        loop {
            for &y in &indicators {
                self.p.set_column_bounds(y, 0.0, if off.contains(&y) { 0.0 } else { 1.0 });
                self.p.set_integer(y, true);
            }
            self.p.set_column_objective(&objective, false);
            let sol = match self.p.solve() {
                Ok(sol) => sol,
                Err(e) => {
                    error = Some(e);
                    break;
                }
            };
            let counted = |y: usize| sol.values[y] > 0.5;
            let uncounted: Vec<usize> = self
                .imports
                .iter()
                .filter_map(|i| i.indicator.filter(|&y| !counted(y) && i.direction * sol.fluxes[i.j] > TRACE))
                .collect();
            let size = indicators.iter().filter(|&&y| counted(y)).count() + uncounted.len();
            if best.as_ref().is_some_and(|(m, _)| m.len() <= size - uncounted.len()) {
                break;
            }
            let chosen: Vec<(usize, bool)> = indicators.iter().map(|&y| (y, counted(y) || uncounted.contains(&y))).collect();
            match self.fixed(&chosen) {
                Ok(m) if best.as_ref().is_none_or(|(b, _)| m.len() < b.len()) => best = Some((m, self.chosen.clone())),
                Ok(_) => {}
                Err(e) if e.is_infeasible() => {}
                Err(e) => return Err(e),
            }
            if uncounted.is_empty() {
                break;
            }
            off.extend(uncounted);
        }
        for &y in &indicators {
            self.p.set_column_bounds(y, 0.0, 1.0);
            self.p.set_integer(y, true);
        }
        match best {
            Some((medium, chosen)) => {
                self.chosen = chosen;
                Ok(medium)
            }
            None => Err(error.unwrap_or(Error::NotOptimal(crate::Status::Infeasible))),
        }
    }

    /// The least total import with the indicators fixed to `chosen`.
    fn fixed(&mut self, chosen: &[(usize, bool)]) -> Result<Medium, Error> {
        self.chosen = chosen.iter().filter(|c| c.1).map(|c| c.0).collect();
        for &(y, on) in chosen {
            let v = if on { 1.0 } else { 0.0 };
            self.p.set_column_bounds(y, v, v);
            self.p.set_integer(y, false);
        }
        self.least_flux()
    }

    /// Excludes the last medium with the fewest imports from later solves:
    /// at most `size - 1` of its components together.
    fn exclude_last(&mut self) {
        let cut: Vec<(usize, f64)> = self.chosen.iter().map(|&y| (y, 1.0)).collect();
        self.p.add_row(&cut, ..=(cut.len() as f64 - 1.0));
    }
}

/// Adds `import <= M y` with a binary `y` per import. Each `M` is the
/// most the exchange can import at the required growth, one LP each: the
/// tightest valid big-M. With the bounds' 1000 instead, an indicator within
/// the solver's integrality tolerance of 0 (about 1e-6) would allow 1e-3 of
/// import for free, more than the trace elements a medium needs.
fn add_indicators(model: &Model, p: &mut FluxProblem, imports: &mut Vec<Import>) -> Result<(), Error> {
    let big = model
        .reactions
        .iter()
        .flat_map(|r| [r.lower_bound.abs(), r.upper_bound.abs()])
        .filter(|b| b.is_finite())
        .fold(1000.0, f64::max);
    // re-solve once so the threads' copies start from a basis
    p.optimize()?;
    let caps = par_map(p, imports, |p, i| {
        p.set_column_objective(&[(i.j, i.direction)], true);
        match p.optimize() {
            Ok(z) => Ok(z.min(big)),
            Err(e) if e.is_unbounded() => Ok(big),
            Err(e) => Err(e),
        }
    })
    .into_iter()
    .collect::<Result<Vec<f64>, Error>>()?;
    // exchanges that can't import at this growth rate need no indicator
    let mut kept = Vec::with_capacity(imports.len());
    for (mut i, cap) in imports.drain(..).zip(caps) {
        if cap <= TRACE {
            continue;
        }
        let y = p.add_column(0.0..=1.0, 0.0).index();
        p.set_integer(y, true);
        p.add_row(&[(i.j, i.direction), (y, -cap)], ..=0.0);
        i.indicator = Some(y);
        kept.push(i);
    }
    *imports = kept;
    Ok(())
}

/// A growth medium: the exchanges that take something up, with their
/// import fluxes (positive). Index it by reaction id: `medium["EX_glc__D_e"]`
/// is the import flux, 0 for an exchange outside the medium.
#[derive(Debug, Clone)]
pub struct Medium {
    /// `(reaction index, import flux)`, in model order.
    pub uptakes: Vec<(usize, f64)>,
    ids: Ids,
}

impl Medium {
    /// The number of components.
    pub fn len(&self) -> usize {
        self.uptakes.len()
    }

    pub fn is_empty(&self) -> bool {
        self.uptakes.is_empty()
    }

    /// The total import flux.
    pub fn total(&self) -> f64 {
        self.uptakes.iter().map(|(_, v)| v).sum()
    }

    /// `(reaction id, import flux)` per component, in model order.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = (&str, f64)> {
        self.uptakes.iter().map(|&(j, v)| (self.ids.id(j), v))
    }

    /// The components' reaction ids.
    pub fn ids(&self) -> Vec<&str> {
        self.iter().map(|(id, _)| id).collect()
    }

    /// A reaction's import flux, 0 if it isn't in the medium; an error if
    /// the model has no such reaction.
    pub fn uptake(&self, reaction: impl Key) -> Result<f64, Error> {
        let j = self.ids.require(reaction)?;
        Ok(self.uptakes.iter().find(|u| u.0 == j).map_or(0.0, |u| u.1))
    }

    pub fn contains(&self, reaction: impl Key) -> bool {
        self.ids.require(reaction).is_ok_and(|j| self.uptakes.iter().any(|u| u.0 == j))
    }
}

impl<K: Key> Index<K> for Medium {
    type Output = f64;

    /// # Panics
    ///
    /// If the model has no such reaction; [`Medium::uptake`] returns an
    /// error instead.
    fn index(&self, reaction: K) -> &f64 {
        let j = self.ids.require(reaction).unwrap_or_else(|e| panic!("{e}"));
        self.uptakes.iter().find(|u| u.0 == j).map_or(&0.0, |u| &u.1)
    }
}
