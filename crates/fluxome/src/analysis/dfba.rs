//! Dynamic FBA of a batch culture (Varma & Palsson 1994; the static
//! optimization approach of Mahadevan et al. 2002).
//!
//! ```no_run
//! # fn main() -> fluxome::Result<()> {
//! let model = fluxome::read("e_coli_core.json")?;
//! let run = model
//!     .dfba()
//!     .biomass(0.01)                                  // gDW/L
//!     .metabolite("EX_glc__D_e", 15.0)                // mmol/L at the start
//!     .uptake("EX_glc__D_e", 10.0, 0.015)            // vmax, Km
//!     .metabolite("EX_ac_e", 0.0)                     // track secreted acetate
//!     .step(0.05)
//!     .until(12.0)
//!     .run()?;
//! for p in &run.points {
//!     println!("{:5.2} h  {:.3} gDW/L  glucose {:.2} mM", p.time, p.biomass, run.concentration(p, "EX_glc__D_e"));
//! }
//! # Ok(())
//! # }
//! ```
//!
//! At each step the uptake bound of every tracked exchange is the smaller
//! of its Michaelis-Menten rate `vmax S / (Km + S)` (if set) and what is
//! left, `S / (X dt)`. FBA gives the growth rate `mu` and the exchange
//! fluxes `v`. Over the step, biomass grows as `X e^(mu dt)`, and each
//! concentration changes by `v X (e^(mu dt) - 1) / mu`. Exchanges are
//! taken in the BiGG orientation, `met <=>`, where uptake is negative flux.
//! The run stops at `until`, or when the culture can't grow.

use std::collections::HashMap;

use crate::analysis::problem_for;
use crate::ids::Key;
use crate::{Error, Model, Solver};

/// A dynamic FBA simulation; see [`Model::dfba`].
#[must_use = "call .run() to simulate"]
pub struct Dfba<'a> {
    model: &'a Model,
    biomass: f64,
    tracked: Vec<(Result<usize, Error>, f64)>,
    kinetics: Vec<(Result<usize, Error>, f64, f64)>,
    step: f64,
    until: f64,
    solver: Option<Solver>,
}

impl Model {
    /// Dynamic FBA of a batch culture: track biomass and the concentrations
    /// of some exchanged metabolites over time. See the
    /// [module docs](crate::analysis::dfba).
    pub fn dfba(&self) -> Dfba<'_> {
        Dfba { model: self, biomass: 0.01, tracked: vec![], kinetics: vec![], step: 0.1, until: 10.0, solver: None }
    }
}

impl Dfba<'_> {
    /// Initial biomass in gDW/L (default 0.01).
    pub fn biomass(mut self, biomass: f64) -> Self {
        self.biomass = biomass;
        self
    }

    /// Tracks the metabolite of an exchange reaction, starting at
    /// `concentration` mmol/L. Its uptake is then limited by what is left.
    pub fn metabolite(mut self, exchange: impl Key, concentration: f64) -> Self {
        self.tracked.push((self.model.require_reaction(exchange), concentration));
        self
    }

    /// Michaelis-Menten uptake for a tracked exchange: at most
    /// `vmax S / (km + S)` mmol/gDW/h.
    pub fn uptake(mut self, exchange: impl Key, vmax: f64, km: f64) -> Self {
        self.kinetics.push((self.model.require_reaction(exchange), vmax, km));
        self
    }

    /// Time step in hours (default 0.1).
    pub fn step(mut self, dt: f64) -> Self {
        self.step = dt;
        self
    }

    /// End time in hours (default 10).
    pub fn until(mut self, t: f64) -> Self {
        self.until = t;
        self
    }

    /// Solve with this solver instead of the default.
    pub fn solver(mut self, solver: Solver) -> Self {
        self.solver = Some(solver);
        self
    }

    pub fn run(self) -> Result<DfbaRun, Error> {
        let m = self.model;
        let finite = [self.step, self.until, self.biomass].iter().all(|x| x.is_finite());
        if !(finite && self.step > 0.0 && self.until >= 0.0 && self.biomass > 0.0) {
            return Err(Error::Model("dFBA needs a positive step and biomass and a nonnegative end time".into()));
        }
        let mut tracked = Vec::with_capacity(self.tracked.len());
        for (j, s) in self.tracked {
            let j = j?;
            if !m.reactions[j].is_boundary() {
                return Err(Error::Model(format!("{:?} isn't an exchange reaction", m.reactions[j].id)));
            }
            if !(s >= 0.0 && s.is_finite()) {
                return Err(Error::Model(format!("concentration {s} for {:?} must be a non-negative number", m.reactions[j].id)));
            }
            if tracked.iter().any(|t: &(usize, f64)| t.0 == j) {
                return Err(Error::Model(format!("{:?} is tracked twice", m.reactions[j].id)));
            }
            tracked.push((j, s));
        }
        let mut kinetics: HashMap<usize, (f64, f64)> = HashMap::new();
        for (j, vmax, km) in self.kinetics {
            let j = j?;
            if !tracked.iter().any(|t| t.0 == j) {
                return Err(Error::Model(format!(
                    "uptake kinetics for untracked {:?}; track it with .metabolite",
                    m.reactions[j].id
                )));
            }
            if !(vmax >= 0.0 && vmax.is_finite() && km > 0.0 && km.is_finite()) {
                return Err(Error::Model(format!(
                    "uptake kinetics for {:?} need vmax >= 0 and Km > 0, not {vmax} and {km}",
                    m.reactions[j].id
                )));
            }
            if kinetics.insert(j, (vmax, km)).is_some() {
                return Err(Error::Model(format!("uptake kinetics for {:?} are given twice", m.reactions[j].id)));
            }
        }
        // uptake is negative flux for `met <=>`; flip reactions written the other way
        let sign: Vec<f64> = tracked.iter().map(|&(j, _)| -m.reactions[j].metabolites[0].1).collect();
        let original: Vec<(f64, f64)> =
            tracked.iter().map(|&(j, _)| (m.reactions[j].lower_bound, m.reactions[j].upper_bound)).collect();
        let mut p = problem_for(m, self.solver)?;
        let mut x = self.biomass;
        let mut conc: Vec<f64> = tracked.iter().map(|t| t.1).collect();
        let mut points = vec![Point { time: 0.0, biomass: x, growth: f64::NAN, concentrations: conc.clone() }];
        let dt = self.step;
        let steps = (self.until / dt).round() as usize;
        for step in 1..=steps {
            // largest uptake each metabolite allows this step, as a flux (mmol/gDW/h)
            for (k, &(j, _)) in tracked.iter().enumerate() {
                let available = conc[k] / (x * dt);
                let kinetic = kinetics.get(&j).map_or(f64::INFINITY, |&(vmax, km)| vmax * conc[k] / (km + conc[k]));
                let limit = available.min(kinetic);
                let (lb, ub) = original[k];
                // in the `met <=>` orientation, uptake v >= -limit
                if sign[k] > 0.0 {
                    p.set_column_bounds(j, lb.max(-limit).min(ub), ub);
                } else {
                    p.set_column_bounds(j, lb, ub.min(limit).max(lb));
                }
            }
            let sol = match p.solve() {
                Ok(s) => s,
                Err(e) if e.is_infeasible() => break,
                Err(e) => return Err(e),
            };
            let mu = sol.objective;
            if mu <= 1e-9 {
                if let Some(last) = points.last_mut() {
                    last.growth = mu.max(0.0);
                }
                break;
            }
            let growth_factor = (mu * dt).exp();
            for (k, &(j, _)) in tracked.iter().enumerate() {
                let v = sign[k] * sol.fluxes[j];
                conc[k] = (conc[k] + v * x * (growth_factor - 1.0) / mu).max(0.0);
            }
            x *= growth_factor;
            if let Some(last) = points.last_mut() {
                last.growth = mu;
            }
            points.push(Point { time: step as f64 * dt, biomass: x, growth: f64::NAN, concentrations: conc.clone() });
        }
        let names = tracked.iter().map(|&(j, _)| m.reactions[j].id.clone()).collect();
        Ok(DfbaRun { exchanges: names, points })
    }
}

/// The state of the culture at one time.
#[derive(Debug, Clone, PartialEq)]
pub struct Point {
    /// Hours since the start.
    pub time: f64,
    /// gDW/L.
    pub biomass: f64,
    /// Growth rate (1/h) during the step that starts here; NaN at the end.
    pub growth: f64,
    /// mmol/L of each tracked metabolite, in the order of
    /// [`DfbaRun::exchanges`].
    pub concentrations: Vec<f64>,
}

/// A dynamic FBA trajectory.
#[derive(Debug, Clone, PartialEq)]
pub struct DfbaRun {
    /// The tracked exchange reactions.
    pub exchanges: Vec<String>,
    pub points: Vec<Point>,
}

impl DfbaRun {
    /// The concentration of a tracked exchange's metabolite at a point.
    ///
    /// # Panics
    ///
    /// If `exchange` isn't tracked.
    pub fn concentration(&self, point: &Point, exchange: &str) -> f64 {
        let k = self.exchanges.iter().position(|e| e == exchange).unwrap_or_else(|| panic!("{exchange:?} isn't tracked"));
        point.concentrations[k]
    }

    /// The final state.
    pub fn last(&self) -> &Point {
        self.points.last().expect("a run has its initial point")
    }
}
