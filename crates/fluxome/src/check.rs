//! Model quality checks, in the spirit of [memote](https://memote.readthedocs.io):
//! `model.check().run()?` tests a model's consistency and completeness and
//! scores each test from 0 to 1.
//!
//! | Check | Fails when |
//! |---|---|
//! | `mass_balance`, `charge_balance` | an internal reaction's elements or charges don't sum to zero |
//! | `stoichiometric_consistency` | some metabolite can't be given a positive mass that every internal reaction conserves (Gevorgyan et al. 2008) |
//! | `energy_cycles` | with every boundary closed, a cofactor such as ATP or NADH can be regenerated from nothing (Fritzemeier et al. 2017) |
//! | `growth` | the objective can't carry flux in the model's medium |
//! | `biomass_precursors` | a biomass component can't be produced |
//! | `biomass_weight` | the biomass reaction doesn't make 1 g/mmol of biomass |
//! | `blocked_reactions` | a reaction can't carry flux in the model's medium |
//! | `dead_ends`, `disconnected` | a metabolite can only be produced or only consumed, or is in no reaction |
//! | `duplicates` | two reactions have the same stoichiometry |
//! | `formulas`, `charges`, `gene_rules`, `annotations`, `sbo_terms` | an entity lacks the information |
//!
//! Internal reactions are those that are neither boundary reactions (one
//! metabolite, or SBO exchange, demand or sink terms) nor biomass reactions
//! (SBO:0000629, or "biomass" in the id or name).

use std::collections::HashMap;
use std::fmt;
use std::ops::Index;

use crate::analysis::{par_map, problem_for};
use crate::formula::Formula;
use crate::{Error, Model, Reaction, Solver};

/// The outcome of one check.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Verdict {
    Pass,
    /// Mostly fine (score at least 0.9).
    Warn,
    Fail,
    /// Not scored: the model lacks what the check needs, or the check only
    /// reports.
    Info,
}

impl fmt::Display for Verdict {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Verdict::Pass => "pass",
            Verdict::Warn => "warn",
            Verdict::Fail => "fail",
            Verdict::Info => "info",
        })
    }
}

/// One check of a [`QualityReport`].
#[derive(Debug, Clone, PartialEq)]
pub struct Finding {
    /// Stable identifier, e.g. `"mass_balance"`.
    pub id: &'static str,
    /// Human-readable title, e.g. `"Mass balance"`.
    pub title: &'static str,
    /// Fraction of what was checked that is fine, in `[0, 1]`; `None` for
    /// unscored checks.
    pub score: Option<f64>,
    /// One line: what was found.
    pub summary: String,
    /// The offending reactions or metabolites, with details: `"PGK: C -1"`.
    pub items: Vec<String>,
}

impl Finding {
    pub fn verdict(&self) -> Verdict {
        match self.score {
            None => Verdict::Info,
            Some(s) if s >= 1.0 => Verdict::Pass,
            Some(s) if s >= 0.9 => Verdict::Warn,
            Some(_) => Verdict::Fail,
        }
    }

    fn new(id: &'static str, title: &'static str) -> Finding {
        Finding { id, title, score: None, summary: String::new(), items: vec![] }
    }

    /// Scores `ok` of `total`, with `summary` describing them.
    fn fraction(mut self, ok: usize, total: usize, summary: String) -> Finding {
        self.score = Some(if total == 0 { 1.0 } else { ok as f64 / total as f64 });
        self.summary = summary;
        self
    }

    fn items(mut self, items: Vec<String>) -> Finding {
        self.items = items;
        self
    }
}

/// The results of [`Model::check`]; index by check id:
/// `report["mass_balance"]`.
#[derive(Debug, Clone, PartialEq)]
pub struct QualityReport {
    pub findings: Vec<Finding>,
}

impl QualityReport {
    /// The mean score of the scored checks, in `[0, 1]`.
    pub fn score(&self) -> f64 {
        let scores: Vec<f64> = self.findings.iter().filter_map(|f| f.score).collect();
        if scores.is_empty() { 1.0 } else { scores.iter().sum::<f64>() / scores.len() as f64 }
    }

    pub fn get(&self, id: &str) -> Option<&Finding> {
        self.findings.iter().find(|f| f.id == id)
    }

    pub fn iter(&self) -> std::slice::Iter<'_, Finding> {
        self.findings.iter()
    }
}

impl Index<&str> for QualityReport {
    type Output = Finding;

    /// # Panics
    ///
    /// If there is no check `id`.
    fn index(&self, id: &str) -> &Finding {
        self.get(id).unwrap_or_else(|| panic!("no check {id:?}"))
    }
}

/// Quality checks of a model; see [`Model::check`].
#[must_use = "call .run() to check"]
pub struct Check<'a> {
    model: &'a Model,
    flux: bool,
    solver: Option<Solver>,
}

impl Model {
    /// Checks the model's quality: `model.check().run()?` gives a
    /// [`QualityReport`]. `.flux(false)` skips the checks that solve LPs.
    pub fn check(&self) -> Check<'_> {
        Check { model: self, flux: true, solver: None }
    }
}

impl Check<'_> {
    /// Whether to run the checks that solve LPs (default true): growth,
    /// precursors, blocked reactions, energy cycles and stoichiometric
    /// consistency.
    pub fn flux(mut self, flux: bool) -> Self {
        self.flux = flux;
        self
    }

    /// Solve with this solver instead of the default.
    pub fn solver(mut self, solver: Solver) -> Self {
        self.solver = Some(solver);
        self
    }

    pub fn run(self) -> Result<QualityReport, Error> {
        let m = self.model;
        m.validate()?;
        let roles = Roles::of(m);
        let mut findings = vec![mass_balance(m, &roles), charge_balance(m, &roles)];
        if self.flux {
            findings.push(stoichiometric_consistency(m, &roles, self.solver)?);
            findings.push(energy_cycles(m, &roles, self.solver)?);
            let (growth, precursors) = growth_and_precursors(m, &roles, self.solver)?;
            findings.push(growth);
            findings.push(precursors);
        }
        findings.push(biomass_weight(m, &roles));
        if self.flux {
            findings.push(blocked_reactions(m, self.solver)?);
        }
        findings.extend([dead_ends(m), disconnected(m), duplicates(m, &roles)]);
        findings.extend(completeness(m, &roles));
        Ok(QualityReport { findings })
    }
}

/// What each reaction is.
struct Roles {
    boundary: Vec<bool>,
    biomass: Vec<bool>,
}

impl Roles {
    fn of(m: &Model) -> Roles {
        let sbo =
            |r: &Reaction, terms: &[&str]| r.annotation.get("sbo").is_some_and(|v| v.iter().any(|t| terms.contains(&t.as_str())));
        let boundary = m.reactions.iter().map(|r| r.is_boundary() || sbo(r, &["SBO:0000627", "SBO:0000628", "SBO:0000632"]));
        let biomass = m.reactions.iter().map(|r| {
            sbo(r, &["SBO:0000629"]) || r.id.to_lowercase().contains("biomass") || r.name.to_lowercase().contains("biomass")
        });
        Roles { boundary: boundary.collect(), biomass: biomass.collect() }
    }

    fn internal(&self, j: usize) -> bool {
        !self.boundary[j] && !self.biomass[j]
    }

    fn biomass_reactions(&self) -> impl Iterator<Item = usize> + '_ {
        (0..self.biomass.len()).filter(|&j| self.biomass[j])
    }
}

/// A number with 4 significant digits.
fn short(x: f64) -> String {
    if x == 0.0 || !x.is_finite() {
        return x.to_string();
    }
    let digits = (3 - x.abs().log10().floor() as i32).max(0) as usize;
    format!("{x:.digits$}")
}

fn plural(n: usize, one: &str) -> String {
    if n == 1 { format!("1 {one}") } else { format!("{n} {one}s") }
}

/// Lists up to 1000 items; the rest are counted.
const MAX_ITEMS: usize = 1000;

fn mass_balance(m: &Model, roles: &Roles) -> Finding {
    let formulas: Vec<Option<Formula>> =
        m.metabolites.iter().map(|x| x.formula.as_deref().and_then(|f| f.parse().ok())).collect();
    let (mut checked, mut unknown, mut bad) = (0, 0, vec![]);
    for (j, r) in m.reactions.iter().enumerate().filter(|(j, _)| roles.internal(*j)) {
        let mut sum = Formula::default();
        if !r.metabolites.iter().all(|&(i, c)| formulas[i].as_ref().map(|f| sum.add_scaled(f, c)).is_some()) {
            unknown += 1;
            continue;
        }
        checked += 1;
        let sum = sum.trimmed(1e-6);
        if !sum.is_empty() {
            let terms: Vec<String> = sum.iter().map(|(e, n)| format!("{e} {}", fmt_count(n))).collect();
            bad.push(format!("{}: {}", m.reactions[j].id, terms.join(", ")));
        }
    }
    let summary = format!(
        "{} of {checked} internal reactions with known formulas balanced{}",
        checked - bad.len(),
        if unknown > 0 { format!("; {} not checkable", plural(unknown, "reaction")) } else { String::new() }
    );
    Finding::new("mass_balance", "Mass balance").fraction(checked - bad.len(), checked, summary).items(bad)
}

fn fmt_count(n: f64) -> String {
    if n.fract() == 0.0 { format!("{n:+}") } else { format!("{n:+.4}") }
}

fn charge_balance(m: &Model, roles: &Roles) -> Finding {
    let (mut checked, mut unknown, mut bad) = (0, 0, vec![]);
    for (j, r) in m.reactions.iter().enumerate().filter(|(j, _)| roles.internal(*j)) {
        let charges: Option<Vec<f64>> =
            r.metabolites.iter().map(|&(i, c)| m.metabolites[i].charge.map(|z| c * z as f64)).collect();
        let Some(charges) = charges else {
            unknown += 1;
            continue;
        };
        checked += 1;
        let net: f64 = charges.iter().sum();
        if net.abs() > 1e-6 {
            bad.push(format!("{}: {}", m.reactions[j].id, fmt_count(net)));
        }
    }
    let summary = format!(
        "{} of {checked} internal reactions with known charges balanced{}",
        checked - bad.len(),
        if unknown > 0 { format!("; {} not checkable", plural(unknown, "reaction")) } else { String::new() }
    );
    Finding::new("charge_balance", "Charge balance").fraction(checked - bad.len(), checked, summary).items(bad)
}

/// Gevorgyan et al. (2008): maximize the number of metabolites with a
/// positive mass `m` such that `S_int^T m = 0`. The LP has a mass `m_i >= 0`
/// and an indicator `z_i in [0, 1]` with `z_i <= m_i` per metabolite;
/// scaling makes every metabolite that can have positive mass reach
/// `z_i = 1`.
fn stoichiometric_consistency(m: &Model, roles: &Roles, solver: Option<Solver>) -> Result<Finding, Error> {
    let mut lp = solver.unwrap_or_else(crate::solver::default_solver).backend()?;
    let used: Vec<bool> = {
        let mut used = vec![false; m.num_metabolites()];
        for (_, r) in m.reactions.iter().enumerate().filter(|(j, _)| roles.internal(*j)) {
            for &(i, _) in &r.metabolites {
                used[i] = true;
            }
        }
        used
    };
    let n = m.num_metabolites();
    for _ in 0..n {
        lp.add_column(0.0, f64::INFINITY, 0.0);
    }
    for &u in &used {
        lp.add_column(0.0, if u { 1.0 } else { 0.0 }, 0.0);
    }
    for (_, r) in m.reactions.iter().enumerate().filter(|(j, _)| roles.internal(*j)) {
        lp.add_row(&r.metabolites, 0.0, 0.0);
    }
    for i in 0..n {
        lp.add_row(&[(i, 1.0), (n + i, -1.0)], 0.0, f64::INFINITY);
    }
    let objective: Vec<(usize, f64)> = (0..n).map(|i| (n + i, 1.0)).collect();
    lp.set_objective(&objective, true);
    let sol = lp.solve()?;
    let total = used.iter().filter(|&&u| u).count();
    let bad: Vec<String> =
        (0..n).filter(|&i| used[i] && sol.values[n + i] < 1.0 - 1e-6).map(|i| m.metabolites[i].id.clone()).collect();
    let summary = if bad.is_empty() {
        format!("consistent: every one of {total} metabolites can have a conserved positive mass")
    } else {
        format!("{} can't have a positive mass that internal reactions conserve", plural(bad.len(), "metabolite"))
    };
    Ok(Finding::new("stoichiometric_consistency", "Stoichiometric consistency")
        .fraction(total - bad.len(), total, summary)
        .items(bad))
}

/// The cofactor reactions of Fritzemeier et al. (2017), with BiGG ids in
/// the cytosol: `(name, reactants, products)`.
type Side = &'static [(&'static str, f64)];

const ENERGY: [(&str, Side, Side); 13] = [
    ("ATP", &[("atp", 1.0), ("h2o", 1.0)], &[("adp", 1.0), ("pi", 1.0), ("h", 1.0)]),
    ("GTP", &[("gtp", 1.0), ("h2o", 1.0)], &[("gdp", 1.0), ("pi", 1.0), ("h", 1.0)]),
    ("CTP", &[("ctp", 1.0), ("h2o", 1.0)], &[("cdp", 1.0), ("pi", 1.0), ("h", 1.0)]),
    ("UTP", &[("utp", 1.0), ("h2o", 1.0)], &[("udp", 1.0), ("pi", 1.0), ("h", 1.0)]),
    ("ITP", &[("itp", 1.0), ("h2o", 1.0)], &[("idp", 1.0), ("pi", 1.0), ("h", 1.0)]),
    ("NADH", &[("nadh", 1.0)], &[("nad", 1.0), ("h", 1.0)]),
    ("NADPH", &[("nadph", 1.0)], &[("nadp", 1.0), ("h", 1.0)]),
    ("FADH2", &[("fadh2", 1.0)], &[("fad", 1.0), ("h", 2.0)]),
    ("FMNH2", &[("fmnh2", 1.0)], &[("fmn", 1.0), ("h", 2.0)]),
    ("ubiquinol-8", &[("q8h2", 1.0)], &[("q8", 1.0), ("h", 2.0)]),
    ("menaquinol-8", &[("mql8", 1.0)], &[("mqn8", 1.0), ("h", 2.0)]),
    ("demethylmenaquinol-8", &[("2dmmql8", 1.0)], &[("2dmmq8", 1.0), ("h", 2.0)]),
    ("acetyl-CoA", &[("accoa", 1.0), ("h2o", 1.0)], &[("ac", 1.0), ("coa", 1.0), ("h", 1.0)]),
];

/// Closes every boundary reaction, limits internal ones to `[-1, 1]` in
/// their allowed directions, adds a dissipation reaction for each cofactor
/// in the model, and maximizes it. Any flux means the cofactor is
/// regenerated from nothing.
fn energy_cycles(m: &Model, roles: &Roles, solver: Option<Solver>) -> Result<Finding, Error> {
    let mut closed = m.clone();
    for (j, r) in closed.reactions.iter_mut().enumerate() {
        r.objective_coefficient = 0.0;
        if roles.internal(j) {
            r.lower_bound = if r.lower_bound < 0.0 { -1.0 } else { 0.0 };
            r.upper_bound = if r.upper_bound > 0.0 { 1.0 } else { 0.0 };
        } else {
            r.lower_bound = 0.0;
            r.upper_bound = 0.0;
        }
    }
    let met = |base: &str| m.metabolite_index(&format!("{base}_c"));
    let mut tested = vec![];
    for (name, reactants, products) in ENERGY {
        let terms: Option<Vec<(usize, f64)>> = reactants
            .iter()
            .map(|&(b, c)| met(b).map(|i| (i, -c)))
            .chain(products.iter().map(|&(b, c)| met(b).map(|i| (i, c))))
            .collect();
        if let Some(terms) = terms {
            let id = format!("fluxome_dissipate_{}", name.to_lowercase());
            let reaction = Reaction { id, metabolites: terms, lower_bound: 0.0, upper_bound: 1.0, ..Default::default() };
            tested.push((name, closed.add_reaction(reaction)?));
        }
    }
    // the proton gradient: periplasmic or extracellular protons into the cytosol
    for outside in ["h_p", "h_e"] {
        if let (Some(o), Some(c)) = (m.metabolite_index(outside), met("h")) {
            let reaction = Reaction {
                id: "fluxome_dissipate_proton".into(),
                metabolites: vec![(o, -1.0), (c, 1.0)],
                lower_bound: 0.0,
                upper_bound: 1.0,
                ..Default::default()
            };
            tested.push(("proton motive force", closed.add_reaction(reaction)?));
            break;
        }
    }
    let finding = Finding::new("energy_cycles", "Energy-generating cycles");
    if tested.is_empty() {
        let mut f = finding;
        f.summary = "no known cofactors (BiGG ids such as atp_c) to test".into();
        return Ok(f);
    }
    let mut p = problem_for(&closed, solver)?;
    for &(_, j) in &tested {
        p.set_column_bounds(j, 0.0, 0.0);
    }
    let mut found = vec![];
    for &(name, j) in &tested {
        p.set_column_bounds(j, 0.0, 1.0);
        p.set_column_objective(&[(j, 1.0)], true);
        let z = p.optimize()?;
        p.set_column_bounds(j, 0.0, 0.0);
        if z > 1e-6 {
            found.push(name.to_string());
        }
    }
    let summary = if found.is_empty() {
        format!("none for the {} cofactors tested", tested.len())
    } else {
        format!("{} of {} cofactors regenerated from nothing", found.len(), tested.len())
    };
    // any cycle is a serious error, so one fails the check
    let mut f = finding.fraction(if found.is_empty() { 1 } else { 0 }, 1, summary).items(found);
    f.score = f.score.map(|s| if s < 1.0 { 0.0 } else { s });
    Ok(f)
}

fn growth_and_precursors(m: &Model, roles: &Roles, solver: Option<Solver>) -> Result<(Finding, Finding), Error> {
    let mut p = problem_for(m, solver)?;
    let growth = match p.optimize() {
        Ok(z) if z.abs() > 1e-6 => Finding::new("growth", "Growth").fraction(1, 1, format!("the objective reaches {}", short(z))),
        Ok(_) => Finding::new("growth", "Growth").fraction(0, 1, "the objective can't carry flux in the medium".into()),
        Err(e) if e.is_infeasible() => {
            Finding::new("growth", "Growth").fraction(0, 1, "the model is infeasible in its medium".into())
        }
        Err(e) if e.is_unbounded() => Finding::new("growth", "Growth").fraction(0, 1, "the objective is unbounded".into()),
        Err(e) => return Err(e),
    };
    // each biomass reactant, drained by a demand reaction
    let mut precursors: Vec<usize> = roles
        .biomass_reactions()
        .flat_map(|j| m.reactions[j].metabolites.iter().filter(|(_, c)| *c < 0.0).map(|&(i, _)| i))
        .collect();
    precursors.sort_unstable();
    precursors.dedup();
    let title = "Biomass precursors";
    if precursors.is_empty() {
        let mut f = Finding::new("biomass_precursors", title);
        f.summary = "no biomass reaction".into();
        return Ok((growth, f));
    }
    let mut drained = m.clone();
    for r in &mut drained.reactions {
        r.objective_coefficient = 0.0;
    }
    let first = drained.num_reactions();
    for &i in &precursors {
        let id = format!("fluxome_demand_{}", m.metabolites[i].id);
        drained.add_reaction(Reaction { id, metabolites: vec![(i, -1.0)], upper_bound: 0.0, ..Default::default() })?;
    }
    let p = problem_for(&drained, solver)?;
    let blocked: Vec<String> = par_map(&p, &(0..precursors.len()).collect::<Vec<_>>(), |p, &k| {
        let j = first + k;
        p.set_column_bounds(j, 0.0, 1000.0);
        p.set_column_objective(&[(j, 1.0)], true);
        let z = p.optimize();
        p.set_column_bounds(j, 0.0, 0.0);
        match z {
            Ok(z) if z > 1e-6 => None,
            _ => Some(m.metabolites[precursors[k]].id.clone()),
        }
    })
    .into_iter()
    .flatten()
    .collect();
    let total = precursors.len();
    let summary = format!("{} of {total} biomass components can be produced", total - blocked.len());
    Ok((growth, Finding::new("biomass_precursors", title).fraction(total - blocked.len(), total, summary).items(blocked)))
}

/// memote's biomass consistency: the components of 1 mmol of biomass weigh
/// 1 g, within 0.1%.
fn biomass_weight(m: &Model, roles: &Roles) -> Finding {
    let title = "Biomass weight";
    let mut items = vec![];
    let (mut ok, mut total, mut unknown) = (0, 0, 0);
    for j in roles.biomass_reactions() {
        let r = &m.reactions[j];
        let weight: Option<f64> = r
            .metabolites
            .iter()
            .map(|&(i, c)| {
                m.metabolites[i].formula.as_deref().and_then(|f| f.parse::<Formula>().ok()).and_then(|f| f.mass()).map(|w| -c * w)
            })
            .sum();
        match weight {
            Some(w) => {
                let grams = w / 1000.0;
                total += 1;
                if (grams - 1.0).abs() <= 1e-3 {
                    ok += 1;
                }
                items.push(format!("{}: {} g/mmol", r.id, short(grams)));
            }
            None => unknown += 1,
        }
    }
    if total == 0 {
        let mut f = Finding::new("biomass_weight", title).items(items);
        f.summary = if unknown > 0 { "biomass components lack formulas".into() } else { "no biomass reaction".into() };
        return f;
    }
    let summary = format!("{ok} of {} weigh 1 g/mmol (within 0.1%)", plural(total, "biomass reaction"));
    Finding::new("biomass_weight", title).fraction(ok, total, summary).items(items)
}

/// FASTCC, which finds the same reactions as FVA over the whole feasible
/// space with far fewer LPs.
fn blocked_reactions(m: &Model, solver: Option<Solver>) -> Result<Finding, Error> {
    let mut fastcc = m.fastcc();
    if let Some(s) = solver {
        fastcc = fastcc.solver(s);
    }
    let consistent: std::collections::HashSet<String> = match fastcc.run() {
        Ok(r) => r.into_iter().collect(),
        Err(e) if e.is_infeasible() => {
            return Ok(Finding::new("blocked_reactions", "Blocked reactions").fraction(
                0,
                1,
                "the model is infeasible in its medium".into(),
            ));
        }
        Err(e) => return Err(e),
    };
    let blocked: Vec<String> = m.reactions.iter().filter(|r| !consistent.contains(&r.id)).map(|r| r.id.clone()).collect();
    let n = m.num_reactions();
    let summary = format!("{} of {n} reactions can't carry flux in the medium", blocked.len());
    Ok(Finding::new("blocked_reactions", "Blocked reactions").fraction(n - blocked.len(), n, summary).items(blocked))
}

fn dead_ends(m: &Model) -> Finding {
    let n = m.num_metabolites();
    let (mut made, mut used, mut seen) = (vec![false; n], vec![false; n], vec![false; n]);
    for r in &m.reactions {
        for &(i, c) in &r.metabolites {
            seen[i] = true;
            // forward flux makes products and uses reactants; backward the reverse
            if (c > 0.0 && r.upper_bound > 0.0) || (c < 0.0 && r.lower_bound < 0.0) {
                made[i] = true;
            }
            if (c < 0.0 && r.upper_bound > 0.0) || (c > 0.0 && r.lower_bound < 0.0) {
                used[i] = true;
            }
        }
    }
    let mut items = vec![];
    for i in (0..n).filter(|&i| seen[i]) {
        match (made[i], used[i]) {
            (true, false) => items.push(format!("{}: only produced", m.metabolites[i].id)),
            (false, true) => items.push(format!("{}: only consumed", m.metabolites[i].id)),
            (false, false) => items.push(format!("{}: neither produced nor consumed", m.metabolites[i].id)),
            _ => {}
        }
    }
    let total = seen.iter().filter(|&&s| s).count();
    let summary = format!("{} of {total} metabolites can only be produced or only consumed", items.len());
    Finding::new("dead_ends", "Dead-end metabolites").fraction(total - items.len(), total, summary).items(items)
}

fn disconnected(m: &Model) -> Finding {
    let mut seen = vec![false; m.num_metabolites()];
    for r in &m.reactions {
        for &(i, _) in &r.metabolites {
            seen[i] = true;
        }
    }
    let items: Vec<String> = (0..seen.len()).filter(|&i| !seen[i]).map(|i| m.metabolites[i].id.clone()).collect();
    let n = seen.len();
    let summary = format!("{} of {n} metabolites are in no reaction", items.len());
    Finding::new("disconnected", "Disconnected metabolites").fraction(n - items.len(), n, summary).items(items)
}

/// Reactions with the same stoichiometry, up to direction and a positive
/// factor.
fn duplicates(m: &Model, roles: &Roles) -> Finding {
    let key = |r: &Reaction| -> Option<Vec<(usize, i64)>> {
        let pivot = r.metabolites.iter().min_by_key(|t| t.0)?.1;
        let mut k: Vec<(usize, i64)> = r.metabolites.iter().map(|&(i, c)| (i, (c / pivot * 1e6).round() as i64)).collect();
        k.sort_unstable();
        Some(k)
    };
    let mut groups: HashMap<Vec<(usize, i64)>, Vec<usize>> = HashMap::new();
    for (j, r) in m.reactions.iter().enumerate().filter(|(j, _)| roles.internal(*j)) {
        if let Some(k) = key(r) {
            groups.entry(k).or_default().push(j);
        }
    }
    let mut items: Vec<(usize, String)> = groups
        .into_values()
        .filter(|g| g.len() > 1)
        .map(|g| (g[0], g.iter().map(|&j| m.reactions[j].id.as_str()).collect::<Vec<_>>().join(" = ")))
        .collect();
    items.sort();
    let dup: usize = items.iter().map(|(_, s)| s.matches(" = ").count()).sum();
    let total = (0..m.num_reactions()).filter(|&j| roles.internal(j)).count();
    let summary = format!("{} of {total} internal reactions duplicate another", dup);
    Finding::new("duplicates", "Duplicate reactions")
        .fraction(total - dup, total, summary)
        .items(items.into_iter().map(|(_, s)| s).collect())
}

fn completeness(m: &Model, roles: &Roles) -> Vec<Finding> {
    let count = |items: Vec<String>, total: usize| (total - items.len(), total, items);
    let lacking = |ids: Vec<&str>| -> Vec<String> {
        let mut v: Vec<String> = ids.into_iter().map(String::from).collect();
        v.truncate(MAX_ITEMS);
        v
    };
    let mut out = vec![];
    let mets = &m.metabolites;
    let (ok, total, items) = count(
        lacking(
            mets.iter()
                .filter(|x| x.formula.as_deref().is_none_or(|f| f.parse::<Formula>().is_err()))
                .map(|x| x.id.as_str())
                .collect(),
        ),
        mets.len(),
    );
    out.push(
        Finding::new("formulas", "Metabolite formulas")
            .fraction(ok, total, format!("{ok} of {total} metabolites have a formula"))
            .items(items),
    );
    let (ok, total, items) =
        count(lacking(mets.iter().filter(|x| x.charge.is_none()).map(|x| x.id.as_str()).collect()), mets.len());
    out.push(
        Finding::new("charges", "Metabolite charges")
            .fraction(ok, total, format!("{ok} of {total} metabolites have a charge"))
            .items(items),
    );
    let internal: Vec<&Reaction> = (0..m.num_reactions()).filter(|&j| roles.internal(j)).map(|j| &m.reactions[j]).collect();
    let (ok, total, items) =
        count(lacking(internal.iter().filter(|r| r.gpr.is_none()).map(|r| r.id.as_str()).collect()), internal.len());
    let mut rules = Finding::new("gene_rules", "Gene rules")
        .fraction(ok, total, format!("{ok} of {total} internal reactions have a gene rule"))
        .items(items);
    // spontaneous and transport reactions legitimately lack rules
    rules.score = None;
    out.push(rules);
    let annotated = |a: &crate::Annotation| a.keys().any(|k| k != "sbo");
    let missing: Vec<&str> = mets
        .iter()
        .filter(|x| !annotated(&x.annotation))
        .map(|x| x.id.as_str())
        .chain(m.reactions.iter().filter(|r| !annotated(&r.annotation)).map(|r| r.id.as_str()))
        .collect();
    let total = mets.len() + m.reactions.len();
    let (ok, total, items) = count(lacking(missing), total);
    out.push(
        Finding::new("annotations", "Annotations")
            .fraction(ok, total, format!("{ok} of {total} metabolites and reactions have database cross-references"))
            .items(items),
    );
    let has_sbo = |a: &crate::Annotation| a.contains_key("sbo");
    let missing: Vec<&str> = mets
        .iter()
        .filter(|x| !has_sbo(&x.annotation))
        .map(|x| x.id.as_str())
        .chain(m.reactions.iter().filter(|r| !has_sbo(&r.annotation)).map(|r| r.id.as_str()))
        .collect();
    let (ok, total, items) = count(lacking(missing), total);
    out.push(
        Finding::new("sbo_terms", "SBO terms")
            .fraction(ok, total, format!("{ok} of {total} metabolites and reactions have an SBO term"))
            .items(items),
    );
    out
}
