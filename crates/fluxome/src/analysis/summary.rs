//! What a flux distribution takes up and secretes: `model.summary(&sol)`.

use std::fmt;

use crate::formula::Formula;
use crate::{Model, Solution};

/// One exchange of a [`FluxSummary`].
#[derive(Debug, Clone, PartialEq)]
pub struct Exchange {
    /// The boundary reaction's id.
    pub reaction: String,
    /// The exchanged metabolite's id.
    pub metabolite: String,
    /// Rate of uptake or secretion, positive (mmol/gDW/h by convention).
    pub rate: f64,
    /// Carbon atoms per molecule, if the formula is known.
    pub carbons: Option<f64>,
    /// Share of all carbon taken up (or secreted), in `[0, 1]`.
    pub carbon_share: Option<f64>,
}

/// The uptakes and secretions of a solution; see [`Model::summary`].
/// `Display` gives a two-column table.
#[derive(Debug, Clone, PartialEq)]
pub struct FluxSummary {
    pub objective: f64,
    /// Ordered by rate, largest first.
    pub uptake: Vec<Exchange>,
    pub secretion: Vec<Exchange>,
}

impl Model {
    /// The exchanges of `solution`: what it takes up and secretes, with
    /// each one's share of the carbon. Exchanges are boundary reactions
    /// (one metabolite) with flux above 1e-7 (solver noise).
    pub fn summary(&self, solution: &Solution) -> FluxSummary {
        let (mut uptake, mut secretion) = (vec![], vec![]);
        for (j, r) in self.reactions.iter().enumerate() {
            let v = solution.fluxes[j];
            let [(i, c)] = r.metabolites[..] else { continue };
            // the metabolite enters the network at rate c v
            let rate = c * v;
            if rate.abs() <= 1e-7 {
                continue;
            }
            let met = &self.metabolites[i];
            let carbons = met.formula.as_deref().and_then(|f| f.parse::<Formula>().ok()).map(|f| f.count("C"));
            let e =
                Exchange { reaction: r.id.clone(), metabolite: met.id.clone(), rate: rate.abs(), carbons, carbon_share: None };
            if rate > 0.0 { uptake.push(e) } else { secretion.push(e) }
        }
        for side in [&mut uptake, &mut secretion] {
            side.sort_by(|a, b| b.rate.total_cmp(&a.rate));
            let total: f64 = side.iter().filter_map(|e| e.carbons.map(|c| c * e.rate)).sum();
            if total > 0.0 {
                for e in side.iter_mut() {
                    e.carbon_share = e.carbons.map(|c| c * e.rate / total);
                }
            }
        }
        FluxSummary { objective: solution.objective, uptake, secretion }
    }
}

impl fmt::Display for FluxSummary {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(f, "objective {}", self.objective)?;
        for (title, side) in [("uptake", &self.uptake), ("secretion", &self.secretion)] {
            writeln!(f, "\n{title}")?;
            let w = side.iter().map(|e| e.metabolite.len()).max().unwrap_or(0);
            for e in side {
                let share = e.carbon_share.map_or(String::new(), |s| format!("{:>6.2}% C", 100.0 * s));
                writeln!(f, "  {:<w$}  {:>10.4}  {share}  {}", e.metabolite, e.rate, e.reaction)?;
            }
        }
        Ok(())
    }
}
