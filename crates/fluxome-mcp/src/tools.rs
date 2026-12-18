//! The tools: arguments, descriptions and what each runs.

use std::collections::BTreeMap;

use fluxome::analysis::dfba::DfbaRun;
use fluxome::expression::Combine;
use fluxome::{Expression, Model, Normalize, Verdict};
use schemars::JsonSchema;
use serde::de::DeserializeOwned;
use serde::{Deserialize, Serialize};
use serde_json::{Map, Value, json};

use crate::context::Context;
use crate::out::{cap, note_omitted, num, opt};
use crate::{out, schema};

/// Groups of tools a server can be limited to.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Toolset {
    Inspect,
    Analyze,
    Design,
    Context,
    Write,
}

impl Toolset {
    pub const ALL: [Toolset; 5] = [Toolset::Inspect, Toolset::Analyze, Toolset::Design, Toolset::Context, Toolset::Write];

    pub fn name(self) -> &'static str {
        match self {
            Toolset::Inspect => "inspect",
            Toolset::Analyze => "analyze",
            Toolset::Design => "design",
            Toolset::Context => "context",
            Toolset::Write => "write",
        }
    }

    /// One line for the server instructions.
    pub fn purpose(self) -> &'static str {
        match self {
            Toolset::Inspect => "look up what a model contains",
            Toolset::Analyze => "simulate fluxes",
            Toolset::Design => "design media, gap-fills and strains",
            Toolset::Context => "fit fluxes to expression data or extract consistent subnetworks",
            Toolset::Write => "save a model to a new file",
        }
    }

    pub fn parse(s: &str) -> Option<Toolset> {
        Toolset::ALL.into_iter().find(|t| t.name() == s)
    }
}

pub type Run = fn(&Context, Value) -> Result<Value, String>;

pub struct ToolDef {
    pub name: &'static str,
    pub toolset: Toolset,
    pub description: &'static str,
    pub schema: fn() -> Map<String, Value>,
    pub run: Run,
}

impl ToolDef {
    pub fn read_only(&self) -> bool {
        self.toolset != Toolset::Write
    }
}

fn parse<A: DeserializeOwned>(v: Value) -> Result<A, String> {
    serde_json::from_value(v).map_err(|e| format!("invalid arguments: {e}"))
}

macro_rules! tool {
    ($name:literal, $set:ident, $args:ty, $f:ident, $desc:literal) => {
        ToolDef {
            name: $name,
            toolset: Toolset::$set,
            description: $desc,
            schema: schema::of::<$args>,
            run: |ctx, v| $f(ctx, parse::<$args>(v)?),
        }
    };
}

/// Every tool, in the order they are listed.
pub static TOOLS: &[ToolDef] = &[
    tool!(
        "describe_model",
        Inspect,
        ModelOnly,
        describe_model,
        "Size, objective and open uptakes (the medium) of a model file. Start here with an unfamiliar model."
    ),
    tool!(
        "search_model",
        Inspect,
        SearchArgs,
        search_model,
        "Find reactions, metabolites and genes whose id or name contains text, e.g. `glucose`. Exact ids rank first. Use get_entities once you know the ids."
    ),
    tool!(
        "get_entities",
        Inspect,
        EntitiesArgs,
        get_entities,
        "Details of reactions, metabolites or genes by exact id: equation, bounds, gene rule, and the reactions a metabolite or gene takes part in."
    ),
    tool!(
        "check_model",
        Inspect,
        CheckArgs,
        check_model,
        "Quality checks: mass and charge balance, consistency, energy cycles, blocked reactions, annotations. quick skips the checks that solve LPs."
    ),
    tool!(
        "optimize_fluxes",
        Analyze,
        FbaArgs,
        optimize_fluxes,
        "Flux balance analysis: the objective's optimum and a flux distribution reaching it. geometric picks the unique central optimum. For the least total flux, use run_pfba."
    ),
    tool!(
        "run_pfba",
        Analyze,
        PfbaArgs,
        run_pfba,
        "Parsimonious FBA: optimal fluxes with the least total flux, usually the most realistic single flux distribution."
    ),
    tool!(
        "compute_flux_ranges",
        Analyze,
        FvaArgs,
        compute_flux_ranges,
        "Flux variability analysis: each reaction's min and max flux while keeping a fraction of the optimum. Without reactions, the widest ranges come first."
    ),
    tool!(
        "simulate_deletions",
        Analyze,
        DeleteArgs,
        simulate_deletions,
        "Knock out genes or reactions one at a time (or in pairs) and re-optimize. Most harmful first. For a single fixed knockout, pass knockouts to another tool instead."
    ),
    tool!(
        "sample_fluxes",
        Analyze,
        SampleArgs,
        sample_fluxes,
        "Uniform flux sampling (OptGP). Returns mean, sd and 5/50/95% quantiles per reaction, most variable first, not the raw samples."
    ),
    tool!(
        "compute_envelope",
        Analyze,
        EnvelopeArgs,
        compute_envelope,
        "Production envelope: a target reaction's min and max flux along one or two axis fluxes (default: the objective). Use compute_phase_plane for the optimum itself."
    ),
    tool!(
        "compute_phase_plane",
        Analyze,
        PlaneArgs,
        compute_phase_plane,
        "Phenotype phase plane: the objective's optimum over a grid of two fluxes, e.g. glucose and oxygen uptake. Rows follow x; null is infeasible."
    ),
    tool!(
        "simulate_dfba",
        Analyze,
        DfbaArgs,
        simulate_dfba,
        "Dynamic FBA of a batch culture: biomass and tracked concentrations over time."
    ),
    tool!(
        "simulate_community",
        Analyze,
        CommunityArgs,
        simulate_community,
        "SteadyCom: the joint growth rate and member abundances of two or more models sharing one medium."
    ),
    tool!(
        "find_minimal_medium",
        Design,
        MediumArgs,
        find_minimal_medium,
        "The least total uptake that allows a growth rate. minimize_components minimizes the number of uptakes instead (a MILP)."
    ),
    tool!(
        "fill_gaps",
        Design,
        GapfillArgs,
        fill_gaps,
        "Gap-filling: the fewest reactions from a universal model file that let the objective carry flux."
    ),
    tool!(
        "design_knockouts",
        Design,
        OptknockArgs,
        design_knockouts,
        "OptKnock: reaction knockouts that couple a product's secretion to growth (a MILP)."
    ),
    tool!(
        "run_eflux",
        Context,
        EfluxArgs,
        run_eflux,
        "E-Flux: scale reaction bounds by gene expression, then optimize. The simplest expression method; no thresholds to pick."
    ),
    tool!(
        "run_gimme",
        Context,
        GimmeArgs,
        run_gimme,
        "GIMME: near-optimal fluxes that use the least flux through lowly expressed reactions."
    ),
    tool!(
        "run_imat",
        Context,
        ImatArgs,
        run_imat,
        "iMAT: fluxes that agree with the most high/low expression calls (a MILP). No objective needed."
    ),
    tool!(
        "find_consistent_reactions",
        Context,
        ConsistentArgs,
        find_consistent_reactions,
        "FASTCC: the reactions that can carry flux. With core, FASTCORE instead: a small consistent subnetwork containing those reactions."
    ),
    tool!(
        "write_model",
        Write,
        WriteArgs,
        write_model,
        "Save the model, with any edits, to a new .json, .xml, .sbml or .mat file. Never overwrites. consistent_only or core keeps a FASTCC or FASTCORE subnetwork."
    ),
];

// ---- arguments ----

fn one() -> f64 {
    1.0
}
fn limit_50() -> usize {
    50
}

/// Arguments that read a model, edit it, then analyze it.
macro_rules! model_args {
    ($name:ident { $($(#[$m:meta])* $f:ident : $t:ty),* $(,)? }) => {
        #[derive(Deserialize, JsonSchema)]
        #[serde(deny_unknown_fields)]
        struct $name {
            /// Model file path.
            model: String,
            #[serde(default)]
            objective: BTreeMap<String, f64>,
            #[serde(default)]
            minimize: bool,
            /// {reaction: [lower, upper]}; null keeps a side.
            #[serde(default)]
            bounds: BTreeMap<String, [Option<f64>; 2]>,
            #[serde(default)]
            knockouts: Vec<String>,
            $($(#[$m])* $f: $t),*
        }

        impl Edited for $name {
            fn edits(&self) -> Edits<'_> {
                Edits { model: &self.model, objective: &self.objective, minimize: self.minimize, bounds: &self.bounds, knockouts: &self.knockouts }
            }
        }
    };
}

pub struct Edits<'a> {
    pub model: &'a str,
    pub objective: &'a BTreeMap<String, f64>,
    pub minimize: bool,
    pub bounds: &'a BTreeMap<String, [Option<f64>; 2]>,
    pub knockouts: &'a [String],
}

trait Edited {
    fn edits(&self) -> Edits<'_>;
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct ModelOnly {
    /// Model file path.
    model: String,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct SearchArgs {
    /// Model file path.
    model: String,
    /// Text to find in ids and names, ignoring case.
    query: String,
    #[serde(default = "limit_20")]
    #[schemars(range(min = 1, max = 500))]
    limit: usize,
}
fn limit_20() -> usize {
    20
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct EntitiesArgs {
    /// Model file path.
    model: String,
    #[schemars(length(min = 1, max = 50))]
    ids: Vec<String>,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct CheckArgs {
    /// Model file path.
    model: String,
    #[serde(default)]
    quick: bool,
    /// Offending items listed per check.
    #[serde(default = "limit_5")]
    #[schemars(range(min = 0, max = 500))]
    limit: usize,
}
fn limit_5() -> usize {
    5
}

#[derive(Deserialize, JsonSchema, Serialize, Clone, Copy)]
#[serde(rename_all = "lowercase")]
enum FbaMethod {
    Fba,
    Geometric,
}

model_args!(FbaArgs {
    #[serde(default = "fba")]
    method: FbaMethod,
    /// Remove internal cycles from the fluxes.
    #[serde(default)]
    loopless: bool,
    /// Return only uptakes and secretions, with carbon shares.
    #[serde(default)]
    summary: bool,
    #[serde(default = "limit_50")]
    #[schemars(range(min = 1, max = 2000))]
    limit: usize,
});

model_args!(PfbaArgs {
    /// Fraction of the optimum to keep.
    #[serde(default = "one")]
    #[schemars(range(min = 0.0, max = 1.0))]
    fraction: f64,
    /// Remove internal cycles from the fluxes.
    #[serde(default)]
    loopless: bool,
    /// Return only uptakes and secretions, with carbon shares.
    #[serde(default)]
    summary: bool,
    #[serde(default = "limit_50")]
    #[schemars(range(min = 1, max = 2000))]
    limit: usize,
});

model_args!(FvaArgs {
    /// Default: all.
    #[serde(default)]
    reactions: Vec<String>,
    /// Fraction of the optimum to keep; 0 is the whole feasible space.
    #[serde(default = "one")]
    #[schemars(range(min = 0.0, max = 1.0))]
    fraction: f64,
    /// Exact ranges over loop-free fluxes; may solve MILPs.
    #[serde(default)]
    loopless: bool,
    #[serde(default = "limit_50")]
    #[schemars(range(min = 1, max = 2000))]
    limit: usize,
});

#[derive(Deserialize, JsonSchema, Serialize, Clone, Copy, PartialEq)]
#[serde(rename_all = "lowercase")]
enum DeleteKind {
    Genes,
    Reactions,
}

#[derive(Deserialize, JsonSchema, Serialize, Clone, Copy)]
#[serde(rename_all = "lowercase")]
enum DeleteMethod {
    Fba,
    Moma,
    Room,
}

fn fba() -> FbaMethod {
    FbaMethod::Fba
}
fn genes() -> DeleteKind {
    DeleteKind::Genes
}
fn delete_fba() -> DeleteMethod {
    DeleteMethod::Fba
}

fn lethal_threshold() -> f64 {
    0.01
}

model_args!(DeleteArgs {
    #[serde(default = "genes")]
    kind: DeleteKind,
    /// Default: every gene or reaction.
    #[serde(default)]
    ids: Vec<String>,
    /// Delete every pair of ids.
    #[serde(default)]
    pairs: bool,
    /// moma: closest to wild type; room: fewest changed fluxes (a MILP each).
    #[serde(default = "delete_fba")]
    method: DeleteMethod,
    /// Lethal below this fraction of the wild type's objective.
    #[serde(default = "lethal_threshold")]
    #[schemars(range(min = 0.0, max = 1.0))]
    threshold: f64,
    #[serde(default)]
    lethal_only: bool,
    #[serde(default = "limit_50")]
    #[schemars(range(min = 1, max = 2000))]
    limit: usize,
});

fn samples_default() -> usize {
    1000
}
fn thinning_default() -> usize {
    100
}

model_args!(SampleArgs {
    #[serde(default = "samples_default")]
    #[schemars(range(min = 10, max = 10000))]
    samples: usize,
    /// Steps between kept samples.
    #[serde(default = "thinning_default")]
    #[schemars(range(min = 1, max = 10000))]
    thinning: usize,
    #[serde(default)]
    seed: u64,
    /// Keep the objective within this fraction of its optimum. Default: unconstrained.
    #[schemars(range(min = 0.0, max = 1.0))]
    fraction: Option<f64>,
    /// Reactions to report. Default: the most variable.
    #[serde(default)]
    reactions: Vec<String>,
    #[serde(default = "limit_50")]
    #[schemars(range(min = 1, max = 2000))]
    limit: usize,
});

fn points_20() -> usize {
    20
}

model_args!(EnvelopeArgs {
    /// The reaction whose range is computed, e.g. EX_ac_e.
    target: String,
    /// Axis reactions; two make a grid. Default: the objective.
    #[serde(default)]
    #[schemars(length(max = 2))]
    x: Vec<String>,
    /// Points per axis.
    #[serde(default = "points_20")]
    #[schemars(range(min = 2, max = 100))]
    points: usize,
});

model_args!(PlaneArgs {
    x: String,
    y: String,
    /// Points per axis.
    #[serde(default = "points_20")]
    #[schemars(range(min = 2, max = 50))]
    points: usize,
});

fn biomass_default() -> f64 {
    0.01
}
fn step_default() -> f64 {
    0.1
}
fn until_default() -> f64 {
    10.0
}
fn points_25() -> usize {
    25
}

model_args!(DfbaArgs {
    /// Initial biomass, gDW/L.
    #[serde(default = "biomass_default")]
    biomass: f64,
    /// Tracked metabolites: {exchange reaction: initial mmol/L}, e.g. {"EX_glc__D_e": 15}.
    metabolites: BTreeMap<String, f64>,
    /// Michaelis-Menten uptake: {exchange reaction: [vmax mmol/gDW/h, Km mM]}.
    #[serde(default)]
    uptakes: BTreeMap<String, [f64; 2]>,
    /// Time step, h.
    #[serde(default = "step_default")]
    step: f64,
    /// End time, h.
    #[serde(default = "until_default")]
    until: f64,
    /// Time points returned, evenly spaced, always with the last.
    #[serde(default = "points_25")]
    #[schemars(range(min = 2, max = 500))]
    max_points: usize,
});

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct CommunityArgs {
    /// Member model files.
    #[schemars(length(min = 2, max = 20))]
    models: Vec<String>,
    /// One per model. Default: the file names.
    #[serde(default)]
    names: Vec<String>,
}

fn growth_default() -> f64 {
    0.1
}

model_args!(MediumArgs {
    /// The least growth rate (objective value) the medium must allow.
    #[serde(default = "growth_default")]
    growth: f64,
    #[serde(default)]
    minimize_components: bool,
    /// Up to this many alternative media with the fewest uptakes.
    #[schemars(range(min = 1, max = 20))]
    alternatives: Option<usize>,
});

fn one_usize() -> usize {
    1
}

model_args!(GapfillArgs {
    /// Model file of candidate reactions.
    universal: String,
    /// Objective value to reach. Default: 1% of what the universal model allows.
    growth: Option<f64>,
    #[serde(default = "one_usize")]
    #[schemars(range(min = 1, max = 20))]
    alternatives: usize,
    /// Also allow an exchange reaction for every metabolite.
    #[serde(default)]
    exchanges: bool,
});

model_args!(OptknockArgs {
    /// The product's exchange reaction, e.g. EX_succ_e.
    target: String,
    #[serde(default = "one_usize")]
    #[schemars(range(min = 1, max = 10))]
    max_knockouts: usize,
    /// The least growth the mutant must keep.
    #[serde(default)]
    min_growth: f64,
    /// Reactions that may be knocked out. Default: non-essential internal reactions with gene rules.
    #[serde(default)]
    candidates: Vec<String>,
});

#[derive(Deserialize, JsonSchema, Serialize, Clone, Copy)]
#[serde(rename_all = "lowercase")]
enum Op {
    Min,
    Max,
    Sum,
}

impl Op {
    fn combine(self) -> Combine {
        match self {
            Op::Min => f64::min,
            Op::Max => f64::max,
            Op::Sum => |a, b| a + b,
        }
    }
}

fn op_min() -> Op {
    Op::Min
}
fn op_sum() -> Op {
    Op::Sum
}
fn normalize_max() -> String {
    "max".into()
}

model_args!(EfluxArgs {
    /// Gene expression file: gene and value columns.
    expression: String,
    /// How `and` in gene rules combines values.
    #[serde(default = "op_min")]
    and: Op,
    /// How `or` in gene rules combines values.
    #[serde(default = "op_sum")]
    or: Op,
    /// Divide by `max`, a percentile such as `p95`, or a number.
    #[serde(default = "normalize_max")]
    normalize: String,
    /// Return the optimal fluxes with the least total flux.
    #[serde(default)]
    pfba: bool,
    #[serde(default = "limit_50")]
    #[schemars(range(min = 1, max = 2000))]
    limit: usize,
});

fn fraction_09() -> f64 {
    0.9
}

model_args!(GimmeArgs {
    /// Gene expression file: gene and value columns.
    expression: String,
    /// How `and` in gene rules combines values.
    #[serde(default = "op_min")]
    and: Op,
    /// How `or` in gene rules combines values.
    #[serde(default = "op_sum")]
    or: Op,
    /// Reactions below this are penalized. Default: the median.
    threshold: Option<f64>,
    /// Fraction of the optimum to keep.
    #[serde(default = "fraction_09")]
    #[schemars(range(min = 0.0, max = 1.0))]
    fraction: f64,
    #[serde(default = "limit_50")]
    #[schemars(range(min = 1, max = 2000))]
    limit: usize,
});

model_args!(ImatArgs {
    /// Gene expression file: gene and value columns.
    expression: String,
    /// How `and` in gene rules combines values.
    #[serde(default = "op_min")]
    and: Op,
    /// How `or` in gene rules combines values.
    #[serde(default = "op_sum")]
    or: Op,
    /// At most this is inactive. Default: the 25th percentile.
    low: Option<f64>,
    /// At least this is active. Default: the 75th percentile.
    high: Option<f64>,
    /// The least flux of an active reaction.
    #[serde(default = "one")]
    epsilon: f64,
    /// Seconds before returning the best solution found.
    time_limit: Option<f64>,
    #[serde(default = "limit_50")]
    #[schemars(range(min = 1, max = 2000))]
    limit: usize,
});

fn limit_100() -> usize {
    100
}

model_args!(ConsistentArgs {
    /// Core reactions for FASTCORE. Default: run FASTCC.
    #[serde(default)]
    core: Vec<String>,
    /// Most ids listed.
    #[serde(default = "limit_100")]
    #[schemars(range(min = 0, max = 5000))]
    limit: usize,
});

model_args!(WriteArgs {
    /// New file; its extension picks the format.
    out: String,
    /// Keep only reactions that can carry flux (FASTCC).
    #[serde(default)]
    consistent_only: bool,
    /// Keep a FASTCORE subnetwork around these reactions.
    #[serde(default)]
    core: Vec<String>,
});

// ---- implementations ----

/// The model of `a`, read, with its edits applied.
fn edited(ctx: &Context, a: &impl Edited) -> Result<Model, String> {
    let e = a.edits();
    let mut m = Model::clone(&ctx.load(e.model)?.model);
    for (id, [lo, hi]) in e.bounds {
        let j = m.require_reaction(id.as_str()).map_err(err)?;
        let r = &m.reactions()[j];
        let (lo, hi) = (lo.unwrap_or(r.lower_bound), hi.unwrap_or(r.upper_bound));
        m.set_bounds(j, (lo, hi)).map_err(|_| format!("bounds of {id}: no flux is at least {lo} and at most {hi}"))?;
    }
    m = m.without(e.knockouts.iter().map(|s| s.trim()).filter(|s| !s.is_empty())).map_err(err)?;
    if !e.objective.is_empty() {
        m.set_objective(e.objective.iter().map(|(k, v)| (k.as_str(), *v)), !e.minimize).map_err(err)?;
    } else if e.minimize {
        m.maximize = false;
    }
    Ok(m)
}

fn err(e: fluxome::Error) -> String {
    e.to_string()
}

fn objective_text(m: &Model) -> String {
    let terms: Vec<String> = m
        .reactions()
        .iter()
        .filter(|r| r.objective_coefficient != 0.0)
        .map(|r| if r.objective_coefficient == 1.0 { r.id.clone() } else { format!("{} {}", r.objective_coefficient, r.id) })
        .collect();
    let sense = if m.maximize { "maximize" } else { "minimize" };
    if terms.is_empty() { format!("{sense} nothing") } else { format!("{sense} {}", terms.join(" + ")) }
}

fn describe_model(ctx: &Context, a: ModelOnly) -> Result<Value, String> {
    let loaded = ctx.load(&a.model)?;
    let m = &loaded.model;
    let boundary = m.reactions().iter().filter(|r| r.is_boundary()).count();
    let mut medium: Vec<(&str, f64)> = m
        .reactions()
        .iter()
        .filter(|r| r.is_boundary() && r.lower_bound < 0.0)
        .map(|r| (r.id.as_str(), -r.lower_bound))
        .collect();
    medium.sort_by(|a, b| a.1.total_cmp(&b.1));
    let (medium, omitted) = cap(medium, 100);
    let mut o = json!({
        "id": m.id, "name": m.name,
        "reactions": m.num_reactions(), "boundary_reactions": boundary, "metabolites": m.num_metabolites(),
        "genes": m.num_genes(), "compartments": m.compartments().iter().map(|c| &c.id).collect::<Vec<_>>(),
        "objective": objective_text(m),
        "medium": medium.into_iter().map(|(id, v)| (id.to_string(), num(v))).collect::<Map<_, _>>(),
    });
    note_omitted(&mut o, "medium_omitted", omitted);
    if !m.constraints().is_empty() {
        o["constraints"] = json!(m.constraints().len());
    }
    if !loaded.warnings.is_empty() {
        let (w, more) = cap(loaded.warnings.clone(), 3);
        o["read_warnings"] = json!(w);
        note_omitted(&mut o, "read_warnings_omitted", more);
    }
    Ok(o)
}

/// A reaction, metabolite or gene of a model, by index.
#[derive(Clone, Copy)]
enum Item {
    Reaction(usize),
    Metabolite(usize),
    Gene(usize),
}

impl Item {
    fn all(m: &Model, id: &str) -> Vec<Item> {
        [m.reaction_index(id).map(Item::Reaction), m.metabolite_index(id).map(Item::Metabolite), m.gene_index(id).map(Item::Gene)]
            .into_iter()
            .flatten()
            .collect()
    }

    fn kind(self) -> &'static str {
        match self {
            Item::Reaction(_) => "reaction",
            Item::Metabolite(_) => "metabolite",
            Item::Gene(_) => "gene",
        }
    }

    fn id(self, m: &Model) -> &str {
        match self {
            Item::Reaction(j) => &m.reactions()[j].id,
            Item::Metabolite(i) => &m.metabolites()[i].id,
            Item::Gene(g) => &m.genes()[g].id,
        }
    }

    fn name(self, m: &Model) -> &str {
        match self {
            Item::Reaction(j) => &m.reactions()[j].name,
            Item::Metabolite(i) => &m.metabolites()[i].name,
            Item::Gene(g) => &m.genes()[g].name,
        }
    }
}

fn search_model(ctx: &Context, a: SearchArgs) -> Result<Value, String> {
    let loaded = ctx.load(&a.model)?;
    let m = &loaded.model;
    let q = a.query.to_lowercase();
    let all = (0..m.num_reactions())
        .map(Item::Reaction)
        .chain((0..m.num_metabolites()).map(Item::Metabolite))
        .chain((0..m.num_genes()).map(Item::Gene));
    let mut hits: Vec<(u8, Item)> = all
        .filter_map(|x| {
            let id = x.id(m).to_lowercase();
            let rank = if id == q {
                0
            } else if id.starts_with(&q) {
                1
            } else if id.contains(&q) {
                2
            } else if x.name(m).to_lowercase().contains(&q) {
                3
            } else {
                return None;
            };
            Some((rank, x))
        })
        .collect();
    hits.sort_by_key(|&(rank, _)| rank);
    let (hits, omitted) = cap(hits, a.limit);
    let matches: Vec<Value> = hits
        .into_iter()
        .map(|(_, x)| {
            let mut o = json!({"kind": x.kind(), "id": x.id(m), "name": x.name(m)});
            if let Item::Reaction(j) = x {
                o["equation"] = json!(m.equation(j).unwrap_or_default());
            }
            o
        })
        .collect();
    let mut o = json!({"matches": matches});
    note_omitted(&mut o, "omitted", omitted);
    Ok(o)
}

fn get_entities(ctx: &Context, a: EntitiesArgs) -> Result<Value, String> {
    let loaded = ctx.load(&a.model)?;
    let m = &loaded.model;
    let mut out = Vec::new();
    for id in &a.ids {
        let items = Item::all(m, id);
        if items.is_empty() {
            let hint = [m.require_reaction(id.as_str()), m.require_metabolite(id.as_str()), m.require_gene(id.as_str())]
                .into_iter()
                .find_map(|r| match r {
                    Err(fluxome::Error::NotFound { suggestion: Some(s), .. }) => Some(s),
                    _ => None,
                });
            let hint = hint.map_or(String::new(), |s| format!("; did you mean {s:?}?"));
            return Err(format!("no reaction, metabolite or gene {id:?}{hint}"));
        }
        for x in items {
            out.push(entity(m, x));
        }
    }
    Ok(json!({"entities": out}))
}

fn entity(m: &Model, x: Item) -> Value {
    let mut o = json!({"kind": x.kind(), "id": x.id(m), "name": x.name(m)});
    let uses = |j: usize| match x {
        Item::Reaction(_) => false,
        Item::Metabolite(i) => m.reactions()[j].metabolites.iter().any(|&(k, _)| k == i),
        Item::Gene(g) => m.reactions()[j].gpr.as_ref().is_some_and(|r| r.genes().contains(&g)),
    };
    match x {
        Item::Reaction(j) => {
            let r = &m.reactions()[j];
            o["equation"] = json!(m.equation(j).unwrap_or_default());
            o["bounds"] = json!([num(r.lower_bound), num(r.upper_bound)]);
            o["gene_rule"] = json!(m.gene_rule(j));
            o["subsystem"] = json!(r.subsystem);
            if r.objective_coefficient != 0.0 {
                o["objective_coefficient"] = num(r.objective_coefficient);
            }
        }
        Item::Metabolite(i) => {
            let met = &m.metabolites()[i];
            o["compartment"] = json!(met.compartment);
            o["formula"] = json!(met.formula);
            o["charge"] = json!(met.charge);
        }
        Item::Gene(_) => {}
    }
    if !matches!(x, Item::Reaction(_)) {
        let ids: Vec<&str> = (0..m.num_reactions()).filter(|&j| uses(j)).map(|j| m.reactions()[j].id.as_str()).collect();
        let (ids, omitted) = cap(ids, 50);
        o["reactions"] = json!(ids);
        note_omitted(&mut o, "reactions_omitted", omitted);
    }
    o
}

fn check_model(ctx: &Context, a: CheckArgs) -> Result<Value, String> {
    let loaded = ctx.load(&a.model)?;
    let m = &loaded.model;
    let report = m.check().flux(!a.quick).run().map_err(err)?;
    let checks: Vec<Value> = report
        .iter()
        .map(|f| {
            let mut o = json!({"id": f.id, "verdict": f.verdict().to_string(), "score": opt(f.score), "summary": f.summary});
            if f.verdict() != Verdict::Pass && !f.items.is_empty() {
                let (items, omitted) = cap(f.items.clone(), a.limit);
                if !items.is_empty() {
                    o["items"] = json!(items);
                }
                note_omitted(&mut o, "items_omitted", omitted);
            }
            o
        })
        .collect();
    Ok(json!({"score": num(report.score()), "checks": checks}))
}

fn optimize_fluxes(ctx: &Context, a: FbaArgs) -> Result<Value, String> {
    let m = edited(ctx, &a)?;
    let mut sol = match a.method {
        FbaMethod::Fba => m.fba(),
        FbaMethod::Geometric => m.geometric_fba().run(),
    }
    .map_err(err)?;
    if a.loopless {
        sol = m.remove_loops(&sol).map_err(err)?;
    }
    Ok(if a.summary { out::summary(&m, &sol) } else { out::solution(&sol, a.limit) })
}

fn run_pfba(ctx: &Context, a: PfbaArgs) -> Result<Value, String> {
    let m = edited(ctx, &a)?;
    let mut sol = m.pfba().fraction(a.fraction).run().map_err(err)?;
    if a.loopless {
        sol = m.remove_loops(&sol).map_err(err)?;
    }
    if a.summary {
        return Ok(out::summary(&m, &sol));
    }
    let mut o = out::solution(&sol, a.limit);
    o["total_flux"] = num(sol.total_flux());
    Ok(o)
}

fn compute_flux_ranges(ctx: &Context, a: FvaArgs) -> Result<Value, String> {
    let m = edited(ctx, &a)?;
    let mut fva = m.fva().fraction(a.fraction);
    if a.loopless {
        fva = fva.loopless();
    }
    if !a.reactions.is_empty() {
        fva = fva.reactions(a.reactions.iter().map(String::as_str));
    }
    let r = fva.run().map_err(err)?;
    let mut rows: Vec<(&str, f64, f64)> = r.iter().collect();
    if a.reactions.is_empty() {
        rows.sort_by(|x, y| (y.2 - y.1).total_cmp(&(x.2 - x.1)));
    }
    let (rows, omitted) = cap(rows, a.limit);
    let ranges: Map<String, Value> = rows.into_iter().map(|(id, lo, hi)| (id.to_string(), json!([num(lo), num(hi)]))).collect();
    let mut o = json!({"ranges": ranges});
    note_omitted(&mut o, "omitted", omitted);
    Ok(o)
}

fn simulate_deletions(ctx: &Context, a: DeleteArgs) -> Result<Value, String> {
    let m = edited(ctx, &a)?;
    let mut scan = m.deletions();
    if a.kind == DeleteKind::Reactions {
        scan = scan.reactions();
    }
    if !a.ids.is_empty() {
        scan = scan.only(a.ids.iter().map(String::as_str));
    }
    if a.pairs {
        scan = scan.pairs();
    }
    scan = match a.method {
        DeleteMethod::Fba => scan,
        DeleteMethod::Moma => scan.moma(),
        DeleteMethod::Room => scan.room(),
    };
    let d = scan.run().map_err(err)?;
    let total = d.len();
    let lethal = d.iter().filter(|x| x.is_lethal(a.threshold)).count();
    let mut rows: Vec<&fluxome::Deletion> = d.iter().filter(|x| !a.lethal_only || x.is_lethal(a.threshold)).collect();
    // most harmful first; infeasible before any growth
    rows.sort_by(|x, y| x.relative.unwrap_or(-1.0).total_cmp(&y.relative.unwrap_or(-1.0)));
    let (rows, omitted) = cap(rows, a.limit);
    let rows: Vec<Value> = rows
        .into_iter()
        .map(|x| {
            let mut o = json!({"ids": x.ids.join("+"), "objective": opt(x.objective), "relative": opt(x.relative)});
            if x.objective.is_none() {
                o["infeasible"] = json!(true);
            }
            if x.is_lethal(a.threshold) {
                o["lethal"] = json!(true);
            }
            o
        })
        .collect();
    let mut o = json!({"wild_type": num(d.wild_type), "deletions_run": total, "lethal": lethal, "deletions": rows});
    note_omitted(&mut o, "omitted", omitted);
    Ok(o)
}

fn sample_fluxes(ctx: &Context, a: SampleArgs) -> Result<Value, String> {
    let m = edited(ctx, &a)?;
    let mut sampler = m.sample(a.samples).thinning(a.thinning).seed(a.seed);
    if let Some(f) = a.fraction {
        sampler = sampler.fraction(f);
    }
    let s = sampler.run().map_err(err)?;
    let stat = |r: fluxome::Result<f64>| r.map_err(err);
    let ids: Vec<String> = if a.reactions.is_empty() {
        let mut all: Vec<(String, f64)> =
            s.reaction_ids().iter().map(|id| Ok((id.to_string(), stat(s.std_dev(id))?))).collect::<Result<_, String>>()?;
        all.sort_by(|x, y| y.1.total_cmp(&x.1));
        all.into_iter().map(|x| x.0).collect()
    } else {
        a.reactions.clone()
    };
    let (ids, omitted) = cap(ids, a.limit);
    let mut stats = Map::new();
    for id in ids {
        let row = [
            stat(s.mean(id.as_str()))?,
            stat(s.std_dev(id.as_str()))?,
            stat(s.quantile(id.as_str(), 0.05))?,
            stat(s.quantile(id.as_str(), 0.5))?,
            stat(s.quantile(id.as_str(), 0.95))?,
        ];
        stats.insert(id, json!(row.map(num)));
    }
    let mut o = json!({"samples": s.num_samples(), "columns": ["mean", "sd", "p5", "p50", "p95"], "stats": stats});
    note_omitted(&mut o, "omitted", omitted);
    Ok(o)
}

fn compute_envelope(ctx: &Context, a: EnvelopeArgs) -> Result<Value, String> {
    let m = edited(ctx, &a)?;
    let mut e = m.envelope(a.target.as_str()).points(a.points);
    if !a.x.is_empty() {
        e = e.x(a.x.iter().map(String::as_str));
    }
    let r = e.run().map_err(err)?;
    let xs = r.x_ids();
    let yields = r.iter().any(|p| p.carbon_yield_max.is_some());
    let mut columns: Vec<&str> = xs.clone();
    columns.extend(["min", "max"]);
    if yields {
        columns.extend(["carbon_yield_min", "carbon_yield_max"]);
    }
    let points: Vec<Value> = r
        .iter()
        .map(|p| {
            let mut row: Vec<Value> = p.x.iter().map(|&v| num(v)).collect();
            row.extend([opt(p.min), opt(p.max)]);
            if yields {
                row.extend([opt(p.carbon_yield_min), opt(p.carbon_yield_max)]);
            }
            Value::Array(row)
        })
        .collect();
    Ok(json!({"target": r.target_id(), "carbon_sources": r.carbon_source_ids(), "columns": columns, "points": points}))
}

fn compute_phase_plane(ctx: &Context, a: PlaneArgs) -> Result<Value, String> {
    let m = edited(ctx, &a)?;
    let p = m.phase_plane(a.x.as_str(), a.y.as_str()).points(a.points).run().map_err(err)?;
    let (na, nb) = (p.axis(0).len(), p.axis(1).len());
    let grid: Vec<Vec<Value>> = (0..na).map(|i| (0..nb).map(|j| opt(p.at(i, j).objective)).collect()).collect();
    let axis = |k: usize| p.axis(k).iter().map(|&v| num(v)).collect::<Vec<_>>();
    let [x, y] = p.x_ids();
    Ok(json!({"x": x, "y": y, "x_values": axis(0), "y_values": axis(1), "objective": grid}))
}

fn simulate_dfba(ctx: &Context, a: DfbaArgs) -> Result<Value, String> {
    let m = edited(ctx, &a)?;
    if a.metabolites.is_empty() {
        return Err("metabolites: track at least one exchange".into());
    }
    let mut sim = m.dfba().biomass(a.biomass).step(a.step).until(a.until);
    for (id, c) in &a.metabolites {
        sim = sim.metabolite(id.as_str(), *c);
    }
    for (id, [vmax, km]) in &a.uptakes {
        sim = sim.uptake(id.as_str(), *vmax, *km);
    }
    let run: DfbaRun = sim.run().map_err(err)?;
    let n = run.points.len();
    let every = n.div_ceil(a.max_points.saturating_sub(1).max(1)).max(1);
    let mut columns = vec!["time", "biomass", "growth"];
    columns.extend(run.exchanges.iter().map(String::as_str));
    let points: Vec<Value> = run
        .points
        .iter()
        .enumerate()
        .filter(|(i, _)| i % every == 0 || i + 1 == n)
        .map(|(_, p)| {
            let mut row = vec![num(p.time), num(p.biomass), num(p.growth)];
            row.extend(p.concentrations.iter().map(|&c| num(c)));
            Value::Array(row)
        })
        .collect();
    Ok(json!({"columns": columns, "points": points}))
}

fn simulate_community(ctx: &Context, a: CommunityArgs) -> Result<Value, String> {
    let loaded = a.models.iter().map(|p| ctx.load(p)).collect::<Result<Vec<_>, _>>()?;
    let names: Vec<String> = if a.names.is_empty() {
        let mut seen: Vec<String> = Vec::new();
        for p in &a.models {
            let stem = std::path::Path::new(p).file_stem().map_or("member".into(), |s| s.to_string_lossy().replace("__", "_"));
            let mut name = stem.clone();
            let mut k = 1;
            while seen.contains(&name) {
                k += 1;
                name = format!("{stem}_{k}");
            }
            seen.push(name);
        }
        seen
    } else if a.names.len() == a.models.len() {
        a.names.clone()
    } else {
        return Err(format!("{} names for {} models", a.names.len(), a.models.len()));
    };
    let community =
        fluxome::Community::new(names.iter().map(String::as_str).zip(loaded.iter().map(|l| &l.model))).map_err(err)?;
    let r = community.steadycom().run().map_err(err)?;
    let ab: Map<String, Value> = r.abundances.iter().map(|(n, x)| (n.clone(), num(*x))).collect();
    Ok(json!({"growth": num(r.growth), "abundances": ab}))
}

fn find_minimal_medium(ctx: &Context, a: MediumArgs) -> Result<Value, String> {
    let m = edited(ctx, &a)?;
    let search = m.minimal_medium().growth(a.growth);
    let media = match a.alternatives {
        Some(k) => search.alternatives(k),
        None if a.minimize_components => search.minimize_components().run().map(|x| vec![x]),
        None => search.run().map(|x| vec![x]),
    }
    .map_err(err)?;
    let list: Vec<Value> = media
        .iter()
        .map(|x| {
            let uptakes: Map<String, Value> = x.iter().map(|(id, v)| (id.to_string(), num(v))).collect();
            json!({"total": num(x.total()), "components": x.len(), "uptakes": uptakes})
        })
        .collect();
    Ok(json!({"media": list}))
}

fn fill_gaps(ctx: &Context, a: GapfillArgs) -> Result<Value, String> {
    let m = edited(ctx, &a)?;
    let db = ctx.load(&a.universal)?;
    let mut fill = m.gapfill(&db.model).alternatives(a.alternatives).exchanges(a.exchanges);
    if let Some(g) = a.growth {
        fill = fill.growth(g);
    }
    let solutions = fill.run().map_err(err)?;
    let solutions: Vec<Value> = solutions
        .iter()
        .map(|s| {
            let adds: Map<String, Value> =
                s.iter().map(|id| (id.clone(), json!(db.model.equation(id.as_str()).unwrap_or_default()))).collect();
            Value::Object(adds)
        })
        .collect();
    Ok(json!({"solutions": solutions}))
}

fn design_knockouts(ctx: &Context, a: OptknockArgs) -> Result<Value, String> {
    let m = edited(ctx, &a)?;
    let mut ok = m.optknock(a.target.as_str()).max_knockouts(a.max_knockouts).min_growth(a.min_growth);
    if !a.candidates.is_empty() {
        ok = ok.candidates(a.candidates.iter().map(String::as_str));
    }
    let d = ok.run().map_err(err)?;
    Ok(
        json!({"knockouts": d.knockouts, "growth": num(d.growth), "production": num(d.production), "guaranteed": num(d.guaranteed)}),
    )
}

fn expression(ctx: &Context, path: &str, m: &Model) -> Result<(Expression, Value), String> {
    let path = ctx.resolve(path)?;
    let expr = Expression::read(&path).map_err(err)?;
    let c = expr.coverage(m);
    if c.matched == 0 {
        return Err(format!("no gene of the model has a value in {}", path.display()));
    }
    let (unknown, more) = cap(c.unknown.clone(), 5);
    let mut g = json!({"with_data": c.matched, "missing": c.missing.len(), "unknown": unknown});
    note_omitted(&mut g, "unknown_omitted", more);
    Ok((expr, g))
}

fn parse_normalize(s: &str) -> Result<Normalize, String> {
    let bad = || format!("normalize {s:?} is not `max`, a percentile such as `p95`, or a number");
    if s == "max" {
        Ok(Normalize::Max)
    } else if let Some(p) = s.strip_prefix('p') {
        let p: f64 = p.parse().map_err(|_| bad())?;
        if (0.0..=100.0).contains(&p) { Ok(Normalize::Quantile(p / 100.0)) } else { Err(bad()) }
    } else {
        s.parse().map(Normalize::Value).map_err(|_| bad())
    }
}

fn run_eflux(ctx: &Context, a: EfluxArgs) -> Result<Value, String> {
    let m = edited(ctx, &a)?;
    let normalize = parse_normalize(&a.normalize)?;
    let (expr, genes) = expression(ctx, &a.expression, &m)?;
    let sol = m.eflux(&expr).rules(a.and.combine(), a.or.combine()).normalize(normalize).pfba(a.pfba).run().map_err(err)?;
    let mut o = out::solution(&sol, a.limit);
    if a.pfba {
        o["total_flux"] = num(sol.total_flux());
    }
    o["genes"] = genes;
    Ok(o)
}

fn run_gimme(ctx: &Context, a: GimmeArgs) -> Result<Value, String> {
    let m = edited(ctx, &a)?;
    let (expr, genes) = expression(ctx, &a.expression, &m)?;
    let mut g = m.gimme(&expr).rules(a.and.combine(), a.or.combine()).fraction(a.fraction);
    if let Some(t) = a.threshold {
        g = g.threshold(t);
    }
    let r = g.run().map_err(err)?;
    let mut o = out::solution(&r.solution, a.limit);
    o["threshold"] = num(r.threshold);
    o["inconsistency"] = num(r.inconsistency);
    let (below, more) = cap(r.used_below.iter().map(|(id, _)| id.clone()).collect(), a.limit);
    o["used_below_threshold"] = json!(below);
    note_omitted(&mut o, "used_below_threshold_omitted", more);
    o["genes"] = genes;
    Ok(o)
}

fn run_imat(ctx: &Context, a: ImatArgs) -> Result<Value, String> {
    let m = edited(ctx, &a)?;
    let (expr, genes) = expression(ctx, &a.expression, &m)?;
    let mut i = m.imat(&expr).rules(a.and.combine(), a.or.combine()).epsilon(a.epsilon);
    if let Some(l) = a.low {
        i = i.low(l);
    }
    if let Some(h) = a.high {
        i = i.high(h);
    }
    if let Some(t) = a.time_limit {
        if !(t.is_finite() && t > 0.0) {
            return Err("time_limit must be a positive number of seconds".into());
        }
        i = i.time_limit(std::time::Duration::from_secs_f64(t));
    }
    let r = i.run().map_err(err)?;
    let mut o = out::solution(&r.solution, a.limit);
    let high_off: Vec<&String> = r.high.iter().filter(|id| !r.active.contains(id)).collect();
    let low_on: Vec<&String> = r.low.iter().filter(|id| !r.inactive.contains(id)).collect();
    o["thresholds"] = json!([num(r.thresholds.0), num(r.thresholds.1)]);
    o["score"] = json!(r.score());
    o["high_active"] = json!(format!("{} of {}", r.active.len(), r.high.len()));
    o["low_inactive"] = json!(format!("{} of {}", r.inactive.len(), r.low.len()));
    let (high_off, a1) = cap(high_off, a.limit);
    let (low_on, a2) = cap(low_on, a.limit);
    o["high_without_flux"] = json!(high_off);
    o["low_with_flux"] = json!(low_on);
    note_omitted(&mut o, "high_without_flux_omitted", a1);
    note_omitted(&mut o, "low_with_flux_omitted", a2);
    o["genes"] = genes;
    Ok(o)
}

fn find_consistent_reactions(ctx: &Context, a: ConsistentArgs) -> Result<Value, String> {
    let m = edited(ctx, &a)?;
    let total = m.num_reactions();
    if a.core.is_empty() {
        let kept = m.fastcc().run().map_err(err)?;
        let blocked: Vec<&str> = m.reactions().iter().map(|r| r.id.as_str()).filter(|id| !kept.iter().any(|k| k == id)).collect();
        let n = blocked.len();
        let (blocked, omitted) = cap(blocked, a.limit);
        let mut o = json!({"reactions": total, "consistent": kept.len(), "blocked_count": n, "blocked": blocked});
        note_omitted(&mut o, "blocked_omitted", omitted);
        Ok(o)
    } else {
        let kept = m.fastcore(&a.core).run().map_err(err)?;
        let n = kept.len();
        let (kept, omitted) = cap(kept, a.limit);
        let mut o = json!({"reactions": total, "kept_count": n, "kept": kept});
        note_omitted(&mut o, "kept_omitted", omitted);
        Ok(o)
    }
}

fn write_model(ctx: &Context, a: WriteArgs) -> Result<Value, String> {
    if a.consistent_only && !a.core.is_empty() {
        return Err("pass consistent_only or core, not both".into());
    }
    let path = ctx.resolve_new(&a.out)?;
    let mut m = edited(ctx, &a)?;
    let kept = if a.consistent_only {
        Some(m.fastcc().run().map_err(err)?)
    } else if !a.core.is_empty() {
        Some(m.fastcore(&a.core).run().map_err(err)?)
    } else {
        None
    };
    if let Some(kept) = kept {
        let drop: Vec<String> = m.reactions().iter().map(|r| r.id.clone()).filter(|id| !kept.contains(id)).collect();
        m.remove_reactions(drop.iter().map(String::as_str)).map_err(err)?;
    }
    let warnings = fluxome::io::write_warnings(&m, &path).map_err(err)?;
    ctx.write_new(&m, &path)?;
    let (warnings, more) = cap(warnings, 5);
    let mut o = json!({"wrote": path.display().to_string(), "reactions": m.num_reactions(), "metabolites": m.num_metabolites(),
                       "genes": m.num_genes(), "warnings": warnings});
    note_omitted(&mut o, "warnings_omitted", more);
    Ok(o)
}
