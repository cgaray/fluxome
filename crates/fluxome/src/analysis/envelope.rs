//! Production envelopes and phenotype phase planes: optima over a grid of
//! fixed fluxes.
//!
//! ```no_run
//! # fn main() -> fluxome::Result<()> {
//! let model = fluxome::read("e_coli_core.json")?;
//! // acetate secretion against growth (the default x axis: the objective)
//! let envelope = model.envelope("EX_ac_e").points(20).run()?;
//! for p in &envelope {
//!     println!("growth {:.3}: acetate in [{:?}, {:?}]", p.x[0], p.min, p.max);
//! }
//! // growth over glucose and oxygen uptake
//! let plane = model.phase_plane("EX_glc__D_e", "EX_o2_e").points(10).run()?;
//! println!("{} points, {} feasible", plane.len(), plane.iter().filter(|p| p.objective.is_some()).count());
//! # Ok(())
//! # }
//! ```
//!
//! Each x axis spans its reaction's flux range over the whole feasible space
//! (FVA at fraction 0), in `points` evenly spaced values; several axes give
//! the grid of all their combinations, the last axis varying fastest, as
//! cobrapy's `production_envelope`. At each grid point the x fluxes are
//! fixed and the target is minimized and maximized. The solves run in
//! parallel, each thread warm-starting from its previous solve: all
//! minimizations, then all maximizations, so that consecutive solves are of
//! neighboring points.

use std::ops::Index;

use crate::analysis::{par_map, problem_for};
use crate::formula::Formula;
use crate::ids::{Ids, Key};
use crate::{Error, FluxProblem, Model, Solution, Solver};

/// Range ends and optima smaller than this are 0, as with cobrapy's
/// default tolerance.
const ZERO: f64 = 1e-7;

/// A production envelope; see [`Model::envelope`].
#[must_use = "call .run() to solve"]
pub struct Envelope<'a> {
    model: &'a Model,
    target: Result<usize, Error>,
    x: Option<Result<Vec<usize>, Error>>,
    points: usize,
    carbon_sources: Option<Result<Vec<usize>, Error>>,
    solver: Option<Solver>,
}

/// A phenotype phase plane; see [`Model::phase_plane`].
#[must_use = "call .run() to solve"]
pub struct PhasePlane<'a> {
    model: &'a Model,
    x: Result<[usize; 2], Error>,
    points: usize,
    solver: Option<Solver>,
}

impl Model {
    /// The production envelope of `target`: its minimum and maximum flux at
    /// each point of a grid of x fluxes. The x axis is the model's
    /// objective (usually growth) unless set with `.x([..])`:
    ///
    /// ```no_run
    /// # fn main() -> fluxome::Result<()> {
    /// # let model = fluxome::read("e_coli_core.json")?;
    /// let vs_growth = model.envelope("EX_ac_e").points(20).run()?;
    /// let vs_glucose = model.envelope("EX_ac_e").x(["EX_glc__D_e"]).run()?;
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// Each point also has the target's carbon yield: carbon atoms in the
    /// target per carbon atom taken up, from the metabolites' formulas.
    pub fn envelope(&self, target: impl Key) -> Envelope<'_> {
        Envelope { model: self, target: self.require_reaction(target), x: None, points: 20, carbon_sources: None, solver: None }
    }

    /// The phenotype phase plane of two reactions, usually two uptakes (for
    /// example glucose and oxygen): the optimum of the model's objective
    /// over a 2-D grid of their fluxes, with the shadow prices at each
    /// point. Regions where the shadow prices are constant are the plane's
    /// phases (Edwards et al. 2002).
    pub fn phase_plane(&self, x: impl Key, y: impl Key) -> PhasePlane<'_> {
        let axes = self.require_reaction(x).and_then(|x| Ok([x, self.require_reaction(y)?]));
        PhasePlane { model: self, x: axes, points: 20, solver: None }
    }
}

impl Envelope<'_> {
    /// The x axis reactions (default: the model's objective, which must
    /// then be a single reaction). Two or more give a grid of
    /// `points^k` points.
    pub fn x<K: Key>(mut self, reactions: impl IntoIterator<Item = K>) -> Self {
        self.x = Some(reactions.into_iter().map(|r| self.model.require_reaction(r)).collect());
        self
    }

    /// Points per x axis (default 20).
    pub fn points(mut self, points: usize) -> Self {
        self.points = points;
        self
    }

    /// The uptakes the carbon yield counts (default: the exchanges that
    /// take up carbon in an optimal solution of the model, as cobrapy).
    pub fn carbon_sources<K: Key>(mut self, reactions: impl IntoIterator<Item = K>) -> Self {
        self.carbon_sources = Some(reactions.into_iter().map(|r| self.model.require_reaction(r)).collect());
        self
    }

    /// Solve with this solver instead of the default.
    pub fn solver(mut self, solver: Solver) -> Self {
        self.solver = Some(solver);
        self
    }

    pub fn run(self) -> Result<EnvelopeResult, Error> {
        let model = self.model;
        let target = self.target?;
        let x = match self.x {
            Some(x) => x?,
            None => vec![single_objective(model)?],
        };
        if x.is_empty() {
            return Err(Error::Model("an envelope needs at least one x reaction".into()));
        }
        let mut p = problem_for(model, self.solver)?;
        let carbon_sources = match self.carbon_sources {
            Some(c) => c?,
            None => find_carbon_sources(model, &mut p)?,
        };
        let Grid { axes, points: grid } = make_grid(model, &x, self.points, self.solver)?;
        let carbon = |j: usize| carbon_terms(model, j);
        let inputs: Vec<(usize, Vec<f64>)> = carbon_sources.iter().map(|&j| (j, carbon(j))).collect();
        let output = carbon(target);
        let carbon_yield = |sol: &Solution, value: f64| -> Option<f64> {
            if inputs.is_empty() || output.is_empty() {
                return None;
            }
            let taken: f64 = inputs.iter().map(|(j, c)| carbon_flux(sol.fluxes[*j], c, true)).sum();
            let made = carbon_flux(value, &output, false);
            (taken > 0.0).then(|| made / taken + 0.0)
        };
        let solves = scan(&mut p, &x, &grid, &[(target, 1.0)], &[false, true], |sol| carbon_yield(sol, zeroed(sol.objective)))?;
        let (minima, maxima) = solves.split_at(grid.len());
        let points = grid
            .into_iter()
            .zip(minima.iter().zip(maxima))
            .map(|(x, (lo, hi))| EnvelopePoint {
                x,
                min: lo.objective(),
                max: hi.objective(),
                carbon_yield_min: lo.into_details().flatten(),
                carbon_yield_max: hi.into_details().flatten(),
            })
            .collect();
        Ok(EnvelopeResult { target, x, axes, carbon_sources, points, ids: model.reaction_ids().clone() })
    }
}

impl PhasePlane<'_> {
    /// Points per axis (default 20): `points²` optima.
    pub fn points(mut self, points: usize) -> Self {
        self.points = points;
        self
    }

    /// Solve with this solver instead of the default.
    pub fn solver(mut self, solver: Solver) -> Self {
        self.solver = Some(solver);
        self
    }

    pub fn run(self) -> Result<PhasePlaneResult, Error> {
        let model = self.model;
        let x = self.x?;
        if x[0] == x[1] {
            return Err(Error::Model(format!("a phase plane needs two reactions, not {:?} twice", model.reactions[x[0]].id)));
        }
        let mut p = problem_for(model, self.solver)?;
        let objective = p.objective();
        if objective.is_empty() {
            return Err(Error::Model("the model has no objective".into()));
        }
        let maximize = p.maximizing();
        let Grid { axes, points: grid } = make_grid(model, &x, self.points, self.solver)?;
        let solves = scan(&mut p, &x, &grid, &objective, &[maximize], |sol| {
            let slope = |j: usize| sol.reduced_cost(j).unwrap_or(f64::NAN);
            ([slope(x[0]), slope(x[1])], sol.shadow_prices().map(<[f64]>::to_vec).unwrap_or_default())
        })?;
        let points = grid
            .into_iter()
            .zip(solves)
            .map(|(v, s)| {
                let objective = s.objective();
                let (slopes, shadow_prices) = s.into_details().unwrap_or(([f64::NAN; 2], Vec::new()));
                PhasePoint { x: [v[0], v[1]], objective, slopes, shadow_prices }
            })
            .collect();
        Ok(PhasePlaneResult {
            x,
            axes: [axes[0].clone(), axes[1].clone()],
            points,
            reactions: model.reaction_ids().clone(),
            metabolites: model.metabolite_ids().clone(),
        })
    }
}

/// The objective's reaction, for the default x axis.
fn single_objective(model: &Model) -> Result<usize, Error> {
    let terms: Vec<usize> = (0..model.num_reactions()).filter(|&j| model.reactions[j].objective_coefficient != 0.0).collect();
    match terms[..] {
        [j] => Ok(j),
        [] => Err(Error::Model("the model has no objective to use as the x axis; set one with .x([..])".into())),
        _ => Err(Error::Model("the objective has several reactions; choose the x axis with .x([..])".into())),
    }
}

/// The values of each axis, and the grid points: all their combinations.
struct Grid {
    axes: Vec<Vec<f64>>,
    points: Vec<Vec<f64>>,
}

/// Each axis's `points` values over its reaction's range, and the grid of
/// their combinations (the last axis fastest).
fn make_grid(model: &Model, x: &[usize], points: usize, solver: Option<Solver>) -> Result<Grid, Error> {
    if points == 0 {
        return Err(Error::Model("an envelope needs at least one point per axis".into()));
    }
    let mut fva = model.fva().fraction(0.0).reactions(x.iter().copied());
    if let Some(s) = solver {
        fva = fva.solver(s);
    }
    let ranges = fva.run()?;
    let mut axes: Vec<Vec<f64>> = Vec::with_capacity(x.len());
    for (&j, &(lo, hi)) in x.iter().zip(&ranges.ranges) {
        if !lo.is_finite() || !hi.is_finite() {
            return Err(Error::Model(format!(
                "the flux of {:?} is unbounded; bound it to use it as an axis",
                model.reactions[j].id
            )));
        }
        let (lo, hi) = (zeroed(lo), zeroed(hi));
        let step = if points > 1 { (hi - lo) / (points - 1) as f64 } else { 0.0 };
        axes.push((0..points).map(|i| if i + 1 == points && points > 1 { hi } else { lo + step * i as f64 }).collect());
    }
    let mut grid: Vec<Vec<f64>> = vec![Vec::new()];
    for axis in &axes {
        grid = grid.into_iter().flat_map(|g| axis.iter().map(move |&v| [g.as_slice(), &[v]].concat())).collect();
    }
    Ok(Grid { axes, points: grid })
}

fn zeroed(v: f64) -> f64 {
    if v.abs() < ZERO { 0.0 } else { v }
}

#[derive(Clone, Copy)]
enum ScanPoint<T> {
    Infeasible,
    Unbounded { maximize: bool },
    Optimal { objective: f64, details: T },
}

impl<T> ScanPoint<T> {
    fn objective(&self) -> Option<f64> {
        match self {
            Self::Infeasible => None,
            Self::Unbounded { maximize } => Some(if *maximize { f64::INFINITY } else { f64::NEG_INFINITY }),
            Self::Optimal { objective, .. } => Some(*objective),
        }
    }

    fn into_details(self) -> Option<T> {
        match self {
            Self::Optimal { details, .. } => Some(details),
            Self::Infeasible | Self::Unbounded { .. } => None,
        }
    }
}

/// Optimizes `objective` at every grid point, once per sense in `senses`
/// (`true` maximizes); results are by sense, then by point.
fn scan<T: Send>(
    p: &mut FluxProblem,
    x: &[usize],
    grid: &[Vec<f64>],
    objective: &[(usize, f64)],
    senses: &[bool],
    details: impl Fn(&Solution) -> T + Sync,
) -> Result<Vec<ScanPoint<T>>, Error> {
    // solve once so the threads' copies start from a basis
    p.set_column_objective(objective, senses[0]);
    let _ = p.solve();
    let tasks: Vec<(usize, bool)> = senses.iter().flat_map(|&max| (0..grid.len()).map(move |k| (k, max))).collect();
    par_map(p, &tasks, |p, &(k, maximize)| {
        for (&j, &v) in x.iter().zip(&grid[k]) {
            // fixed up to rounding, so that the ends of each range (FVA
            // optima themselves) stay feasible
            let slack = 1e-9 * v.abs().max(1.0);
            p.set_column_bounds(j, v - slack, v + slack);
        }
        p.set_column_objective(objective, maximize);
        match p.solve() {
            Ok(sol) => Ok(ScanPoint::Optimal { objective: zeroed(sol.objective), details: details(&sol) }),
            Err(e) if e.is_infeasible() => Ok(ScanPoint::Infeasible),
            Err(e) if e.is_unbounded() => Ok(ScanPoint::Unbounded { maximize }),
            Err(e) => Err(e),
        }
    })
    .into_iter()
    .collect()
}

/// Carbon atoms of each of a reaction's metabolites times its coefficient,
/// nonzero only (cobrapy's `_reaction_elements`).
fn carbon_terms(model: &Model, j: usize) -> Vec<f64> {
    model.reactions[j]
        .metabolites
        .iter()
        .map(|&(i, c)| {
            let formula = model.metabolites[i].formula.as_deref().and_then(|f| f.parse::<Formula>().ok());
            c * formula.map_or(0.0, |f| f.count("C"))
        })
        .filter(|&c| c != 0.0)
        .collect()
}

/// Carbon consumed (`consumed`) or produced by a reaction at `flux`.
fn carbon_flux(flux: f64, terms: &[f64], consumed: bool) -> f64 {
    let sign = if consumed { 1.0 } else { -1.0 };
    terms.iter().map(|c| c * flux * sign).filter(|&c| c > 0.0).sum()
}

/// The open uptakes that take up carbon in an optimal solution.
fn find_carbon_sources(model: &Model, p: &mut FluxProblem) -> Result<Vec<usize>, Error> {
    let sol = match p.solve() {
        Ok(sol) => sol,
        Err(e) if e.is_infeasible() || e.is_unbounded() => return Ok(Vec::new()),
        Err(e) => return Err(e),
    };
    Ok(model.exchanges().into_iter().filter(|&j| carbon_flux(sol.fluxes[j], &carbon_terms(model, j), true) > 0.0).collect())
}

/// One grid point of a production envelope.
#[derive(Debug, Clone, PartialEq)]
pub struct EnvelopePoint {
    /// The x fluxes, one per axis.
    pub x: Vec<f64>,
    /// The target's minimum; `None` if the point is infeasible.
    pub min: Option<f64>,
    /// The target's maximum; `None` if the point is infeasible.
    pub max: Option<f64>,
    /// Carbon atoms produced in the target per carbon atom taken up, at
    /// the minimum; `None` without carbon sources or formulas, or if no
    /// carbon is taken up.
    pub carbon_yield_min: Option<f64>,
    /// The carbon yield at the maximum.
    pub carbon_yield_max: Option<f64>,
}

/// A production envelope: rows of [`EnvelopePoint`]s, in grid order.
/// `result[k]` is the k-th point; `result.axis("EX_glc__D_e")` the values
/// of one axis.
#[derive(Debug, Clone)]
pub struct EnvelopeResult {
    /// The target reaction's index.
    pub target: usize,
    /// The x reactions' indices.
    pub x: Vec<usize>,
    /// The carbon sources the yields count.
    pub carbon_sources: Vec<usize>,
    /// The grid points.
    pub points: Vec<EnvelopePoint>,
    axes: Vec<Vec<f64>>,
    ids: Ids,
}

impl EnvelopeResult {
    pub fn len(&self) -> usize {
        self.points.len()
    }

    pub fn is_empty(&self) -> bool {
        self.points.is_empty()
    }

    pub fn iter(&self) -> std::slice::Iter<'_, EnvelopePoint> {
        self.points.iter()
    }

    pub fn target_id(&self) -> &str {
        self.ids.id(self.target)
    }

    pub fn x_ids(&self) -> Vec<&str> {
        self.x.iter().map(|&j| self.ids.id(j)).collect()
    }

    pub fn carbon_source_ids(&self) -> Vec<&str> {
        self.carbon_sources.iter().map(|&j| self.ids.id(j)).collect()
    }

    /// The distinct values of one x axis, in increasing order; an error if
    /// the reaction isn't an axis.
    pub fn axis(&self, reaction: impl Key) -> Result<&[f64], Error> {
        let j = self.ids.require(reaction)?;
        self.x
            .iter()
            .position(|&r| r == j)
            .map(|k| self.axes[k].as_slice())
            .ok_or_else(|| Error::Model(format!("{:?} isn't an x axis of the envelope", self.ids.id(j))))
    }
}

impl Index<usize> for EnvelopeResult {
    type Output = EnvelopePoint;

    fn index(&self, k: usize) -> &EnvelopePoint {
        &self.points[k]
    }
}

impl<'a> IntoIterator for &'a EnvelopeResult {
    type Item = &'a EnvelopePoint;
    type IntoIter = std::slice::Iter<'a, EnvelopePoint>;

    fn into_iter(self) -> Self::IntoIter {
        self.points.iter()
    }
}

/// One grid point of a phase plane.
#[derive(Debug, Clone, PartialEq)]
pub struct PhasePoint {
    /// The fluxes of the two axes.
    pub x: [f64; 2],
    /// The objective's optimum; `None` if the point is infeasible.
    pub objective: Option<f64>,
    /// The change of the optimum per unit change of each axis flux (the
    /// reduced costs of the fixed fluxes); NaN where there's no optimum.
    pub slopes: [f64; 2],
    /// Shadow prices by metabolite, in model order; empty where there's no
    /// optimum.
    pub shadow_prices: Vec<f64>,
}

/// A phenotype phase plane: `points²` [`PhasePoint`]s, the second axis
/// varying fastest. `result[k]` is the k-th point.
#[derive(Debug, Clone)]
pub struct PhasePlaneResult {
    /// The two axis reactions' indices.
    pub x: [usize; 2],
    /// The grid points.
    pub points: Vec<PhasePoint>,
    axes: [Vec<f64>; 2],
    reactions: Ids,
    metabolites: Ids,
}

impl PhasePlaneResult {
    pub fn len(&self) -> usize {
        self.points.len()
    }

    pub fn is_empty(&self) -> bool {
        self.points.is_empty()
    }

    pub fn iter(&self) -> std::slice::Iter<'_, PhasePoint> {
        self.points.iter()
    }

    pub fn x_ids(&self) -> [&str; 2] {
        [self.reactions.id(self.x[0]), self.reactions.id(self.x[1])]
    }

    /// The values of axis 0 or 1.
    pub fn axis(&self, k: usize) -> &[f64] {
        &self.axes[k]
    }

    /// The point at the `i`-th value of the first axis and the `j`-th of
    /// the second.
    pub fn at(&self, i: usize, j: usize) -> &PhasePoint {
        &self.points[i * self.axes[1].len() + j]
    }

    /// A metabolite's shadow price at point `k`; NaN where there's no
    /// optimum.
    pub fn shadow_price(&self, k: usize, metabolite: impl Key) -> Result<f64, Error> {
        let i = self.metabolites.require(metabolite)?;
        Ok(self.points[k].shadow_prices.get(i).copied().unwrap_or(f64::NAN))
    }
}

impl Index<usize> for PhasePlaneResult {
    type Output = PhasePoint;

    fn index(&self, k: usize) -> &PhasePoint {
        &self.points[k]
    }
}

impl<'a> IntoIterator for &'a PhasePlaneResult {
    type Item = &'a PhasePoint;
    type IntoIter = std::slice::Iter<'a, PhasePoint>;

    fn into_iter(self) -> Self::IntoIter {
        self.points.iter()
    }
}
