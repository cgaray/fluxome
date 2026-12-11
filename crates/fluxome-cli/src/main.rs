//! `fluxome`: run analyses on a model file from the command line.
//!
//! Output is a readable table in a terminal, tab-separated values when piped
//! (or with `--tsv`), and JSON with `--json`.

mod complete;
mod examples;
mod progress;
mod style;

use std::io::{BufWriter, IsTerminal, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use clap::builder::TypedValueParser;
use clap::{Args, CommandFactory, Parser, Subcommand, ValueEnum};
use fluxome::expression::Combine;
use fluxome::{
    Coverage, DeletionResult, EnvelopeResult, Error, Expression, Medium, Model, Normalize, PhasePlaneResult, QualityReport,
    Samples, Solution, Solver, Verdict,
};
use serde_json::{Map, Value, json};
use style::{Align, Style, Table, band_plot, fields, heat_map, num, short};

#[derive(Parser)]
#[command(name = "fluxome", version, about = "Constraint-based metabolic modeling", max_term_width = 100, after_help = examples::MAIN)]
struct Cli {
    #[command(subcommand)]
    command: Command,
    /// Write JSON.
    #[arg(long, global = true, conflicts_with = "tsv")]
    json: bool,
    /// Write tab-separated values (the default when output is piped).
    #[arg(long, global = true)]
    tsv: bool,
    /// When to use color in the terminal.
    #[arg(long, global = true, value_enum, default_value_t = ColorChoice::Auto)]
    color: ColorChoice,
    /// LP solver.
    #[arg(long, global = true, env = "FLUXOME_SOLVER", default_value = "feasible", value_parser = solver_parser())]
    solver: Solver,
}

/// The solvers of this build, as `--solver` values.
fn solver_parser() -> impl TypedValueParser<Value = Solver> {
    let names: Vec<&'static str> = Solver::available().map(|s| s.name()).collect();
    clap::builder::PossibleValuesParser::new(names).map(|s| s.parse::<Solver>().expect("a listed solver"))
}

#[derive(Clone, Copy, ValueEnum)]
enum ColorChoice {
    Auto,
    Always,
    Never,
}

/// The model file and changes to it, shared by all commands.
#[derive(Args)]
struct Input {
    /// Model file: SBML (.xml, .sbml), COBRA JSON (.json) or COBRA Toolbox MATLAB (.mat).
    #[arg(add = complete::model_file())]
    model: PathBuf,
    /// Replace the objective, e.g. `EX_ac_e` or `ATPM=1,EX_o2_e=0.1`.
    #[arg(long, value_name = "REACTION[=COEF],...", add = complete::objective())]
    objective: Option<String>,
    /// Minimize the objective instead of maximizing it.
    #[arg(long)]
    minimize: bool,
    /// Set reactions' bounds, e.g. `EX_o2_e=0:1000` (no oxygen uptake); an
    /// empty side keeps the model's (`EX_glc__D_e=-5:`), and `inf` is
    /// unbounded.
    #[arg(long, value_name = "REACTION=LO:HI,...", value_delimiter = ',', add = complete::bounds())]
    bounds: Vec<String>,
    /// Knock out genes or reactions, e.g. `b1779,PFL`: the reactions are
    /// blocked, and so is every reaction whose rule fails without the genes.
    #[arg(long, value_name = "GENE|REACTION,...", value_delimiter = ',', add = complete::genes_or_reactions())]
    knockout: Vec<String>,
}

/// An expression file and how rules combine its values.
#[derive(Args)]
struct ExpressionInput {
    /// Expression file: two columns, gene and value (tab, comma or space separated; header optional).
    expression: PathBuf,
    /// How `and` in gene rules combines values.
    #[arg(long = "and", value_enum, default_value_t = Op::Min, value_name = "OP")]
    and_op: Op,
    /// How `or` in gene rules combines values.
    #[arg(long = "or", value_enum, default_value_t = Op::Sum, value_name = "OP")]
    or_op: Op,
}

#[derive(Clone, Copy, ValueEnum)]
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

/// `max`, `p95` (a percentile) or a number.
/// A finite number: clap would take "nan" and "inf" as f64.
fn number(s: &str) -> Result<f64, String> {
    match s.trim().parse::<f64>() {
        Ok(x) if x.is_finite() => Ok(x),
        _ => Err(format!("{s:?} is not a finite number")),
    }
}

fn parse_normalize(s: &str) -> Result<Normalize, String> {
    let bad = || format!("{s:?} is not `max`, a percentile such as `p95`, or a number");
    if s == "max" {
        Ok(Normalize::Max)
    } else if let Some(p) = s.strip_prefix('p') {
        let p: f64 = p.parse().map_err(|_| bad())?;
        if (0.0..=100.0).contains(&p) { Ok(Normalize::Quantile(p / 100.0)) } else { Err(bad()) }
    } else {
        s.parse().map(Normalize::Value).map_err(|_| bad())
    }
}

#[derive(Subcommand)]
enum Command {
    /// Size, objective and medium of a model.
    #[command(after_help = examples::INFO)]
    Info {
        #[command(flatten)]
        input: Input,
    },
    /// Search reactions, metabolites and genes by id or name, e.g. `glucose`.
    #[command(after_help = examples::FIND)]
    Find {
        #[command(flatten)]
        input: Input,
        /// Text to look for in ids and names, ignoring case.
        query: String,
    },
    /// Reactions, metabolites or genes in detail: equation, bounds, gene
    /// rule, and the reactions a metabolite or gene takes part in.
    #[command(after_help = examples::SHOW)]
    Show {
        #[command(flatten)]
        input: Input,
        /// Ids of reactions, metabolites or genes.
        #[arg(required = true, value_delimiter = ',', add = complete::any_id())]
        ids: Vec<String>,
    },
    /// Flux balance analysis: an optimal flux distribution.
    #[command(after_help = examples::FBA)]
    Fba {
        #[command(flatten)]
        input: Input,
        /// List every reaction, not only those that carry flux.
        #[arg(long)]
        all: bool,
        /// Show only what the solution takes up and secretes, with carbon shares.
        #[arg(long, conflicts_with = "all")]
        summary: bool,
        /// Remove internal cycles from the fluxes (CycleFreeFlux).
        #[arg(long)]
        loopless: bool,
        /// The unique optimum at the center of the optimal face (geometric FBA).
        #[arg(long, conflicts_with = "loopless")]
        geometric: bool,
    },
    /// Parsimonious FBA: the optimal fluxes with the least total flux.
    #[command(after_help = examples::PFBA)]
    Pfba {
        #[command(flatten)]
        input: Input,
        /// Fraction of the optimum to keep.
        #[arg(value_parser = number, allow_negative_numbers = true, long, default_value_t = 1.0)]
        fraction: f64,
        /// List every reaction, not only those that carry flux.
        #[arg(long)]
        all: bool,
        /// Show only what the solution takes up and secretes, with carbon shares.
        #[arg(long, conflicts_with = "all")]
        summary: bool,
        /// Remove internal cycles from the fluxes (CycleFreeFlux).
        #[arg(long)]
        loopless: bool,
    },
    /// Flux variability analysis: each reaction's flux range near the optimum.
    #[command(after_help = examples::FVA)]
    Fva {
        #[command(flatten)]
        input: Input,
        /// Reactions to analyze (default: all).
        #[arg(add = complete::reactions())]
        reactions: Vec<String>,
        /// Fraction of the optimum to keep (0: the whole feasible space).
        #[arg(value_parser = number, allow_negative_numbers = true, long, default_value_t = 1.0)]
        fraction: f64,
        /// Ranges over loopless flux distributions only (exact; may solve MILPs).
        #[arg(long)]
        loopless: bool,
    },
    /// Delete genes (or reactions) one at a time, or in pairs, and re-optimize.
    #[command(after_help = examples::DELETE)]
    Delete {
        #[command(flatten)]
        input: Input,
        /// Genes or reactions to delete (default: all).
        #[arg(add = complete::genes_or_reactions())]
        ids: Vec<String>,
        /// Delete reactions instead of genes.
        #[arg(long)]
        reactions: bool,
        /// Delete every pair of the given ids (or of all genes or reactions).
        #[arg(long)]
        pairs: bool,
        /// A deletion is lethal below this fraction of the wild type's objective.
        #[arg(value_parser = number, allow_negative_numbers = true, long, default_value_t = 0.01)]
        threshold: f64,
        /// List only lethal deletions.
        #[arg(long)]
        lethal: bool,
        /// Predict mutants with linear MOMA (closest to the wild type) instead of FBA.
        #[arg(long, conflicts_with = "room")]
        moma: bool,
        /// Predict mutants with ROOM (fewest changed fluxes; a MILP per deletion).
        #[arg(long)]
        room: bool,
    },
    /// Flux sampling: flux distributions drawn uniformly from the feasible space (OptGP).
    #[command(after_help = examples::SAMPLE)]
    Sample {
        #[command(flatten)]
        input: Input,
        /// Number of samples.
        #[arg(short = 'n', long = "samples", default_value_t = 1000)]
        samples: usize,
        /// Steps between kept samples.
        #[arg(long, default_value_t = 100)]
        thinning: usize,
        /// Seed of the random walk; the same seed gives the same samples.
        #[arg(long, default_value_t = 0)]
        seed: u64,
        /// Keep the objective within this fraction of its optimum (default: unconstrained).
        #[arg(value_parser = number, allow_negative_numbers = true, long)]
        fraction: Option<f64>,
    },
    /// Production envelope: a target flux's range along the objective or other fluxes.
    #[command(after_help = examples::ENVELOPE)]
    Envelope {
        #[command(flatten)]
        input: Input,
        /// The reaction whose range is computed, e.g. `EX_ac_e`.
        #[arg(add = complete::reactions())]
        target: String,
        /// x axis reaction (default: the objective); repeat for a grid.
        #[arg(long = "x", value_name = "REACTION", add = complete::reactions())]
        x: Vec<String>,
        /// Points per x axis.
        #[arg(long, default_value_t = 20)]
        points: usize,
    },
    /// Phenotype phase plane: the optimum over a grid of two fluxes, e.g. glucose and oxygen uptake.
    #[command(after_help = examples::PLANE)]
    Plane {
        #[command(flatten)]
        input: Input,
        /// First axis reaction.
        #[arg(add = complete::reactions())]
        x: String,
        /// Second axis reaction.
        #[arg(add = complete::reactions())]
        y: String,
        /// Points per axis.
        #[arg(long, default_value_t = 20)]
        points: usize,
    },
    /// Minimal medium: the least total uptake (or the fewest uptakes) that allows growth.
    #[command(after_help = examples::MEDIUM)]
    Medium {
        #[command(flatten)]
        input: Input,
        /// The least objective value (growth rate) the medium must allow.
        #[arg(value_parser = number, allow_negative_numbers = true, long, default_value_t = 0.1)]
        growth: f64,
        /// Minimize the number of uptakes instead of the total uptake (a MILP).
        #[arg(long)]
        minimize_components: bool,
        /// Up to this many alternative media with the fewest uptakes.
        #[arg(long, value_name = "K")]
        alternatives: Option<usize>,
    },
    /// Quality checks: balances, consistency, energy cycles, blocked
    /// reactions, annotations.
    #[command(after_help = examples::CHECK)]
    Check {
        #[command(flatten)]
        input: Input,
        /// Skip the checks that solve LPs.
        #[arg(long)]
        quick: bool,
        /// List every offending reaction or metabolite, not only the first few.
        #[arg(long)]
        all: bool,
        /// Exit with an error if any check fails.
        #[arg(long)]
        strict: bool,
    },
    /// Gap-filling: the fewest reactions from a database that let the objective carry flux.
    #[command(after_help = examples::GAPFILL)]
    Gapfill {
        #[command(flatten)]
        input: Input,
        /// The database of candidate reactions (any model file).
        #[arg(add = complete::model_file())]
        universal: PathBuf,
        /// Objective value to reach (default: 1% of what the whole database allows).
        #[arg(value_parser = number, allow_negative_numbers = true, long)]
        growth: Option<f64>,
        /// Number of alternative solutions.
        #[arg(long, default_value_t = 1)]
        alternatives: usize,
        /// Also allow an exchange reaction for every metabolite.
        #[arg(long)]
        exchanges: bool,
    },
    /// OptKnock: reaction knockouts that couple a product to growth (a MILP).
    #[command(after_help = examples::OPTKNOCK)]
    Optknock {
        #[command(flatten)]
        input: Input,
        /// The product's reaction, e.g. `EX_succ_e`.
        #[arg(add = complete::reactions())]
        target: String,
        /// The most knockouts.
        #[arg(short = 'k', long, default_value_t = 1)]
        knockouts: usize,
        /// The least growth the mutant must keep.
        #[arg(value_parser = number, allow_negative_numbers = true, long, default_value_t = 0.0)]
        min_growth: f64,
        /// Reactions that may be knocked out (default: non-essential internal reactions with gene rules).
        #[arg(long, value_delimiter = ',', add = complete::reactions())]
        candidates: Vec<String>,
    },
    /// SteadyCom: the growth rate and abundances of a community of models
    /// sharing their external compartment.
    #[command(after_help = examples::COMMUNITY)]
    Community {
        /// Member models (two or more).
        #[arg(required = true, num_args = 2.., add = complete::model_file())]
        models: Vec<PathBuf>,
        /// Member names, comma-separated (default: the file stems).
        #[arg(long, value_delimiter = ',')]
        names: Vec<String>,
    },
    /// FASTCC: the consistent reactions (those that can carry flux).
    #[command(after_help = examples::FASTCC)]
    Fastcc {
        #[command(flatten)]
        input: Input,
        /// Write the consistent part of the model to this file.
        #[arg(long, value_name = "FILE")]
        out: Option<PathBuf>,
    },
    /// FASTCORE: a small consistent model containing the core reactions.
    #[command(after_help = examples::FASTCORE)]
    Fastcore {
        #[command(flatten)]
        input: Input,
        /// Core reactions; `@FILE` reads ids from a file, one per line.
        #[arg(required = true, add = complete::reactions())]
        core: Vec<String>,
        /// Write the context-specific model to this file.
        #[arg(long, value_name = "FILE")]
        out: Option<PathBuf>,
    },
    /// Dynamic FBA of a batch culture: biomass and concentrations over time.
    #[command(after_help = examples::DFBA)]
    Dfba {
        #[command(flatten)]
        input: Input,
        /// Initial biomass (gDW/L).
        #[arg(value_parser = number, allow_negative_numbers = true, long, default_value_t = 0.01)]
        biomass: f64,
        /// A tracked metabolite by its exchange and initial concentration (mmol/L), e.g. `EX_glc__D_e=15`.
        #[arg(long = "metabolite", value_name = "EXCHANGE=MM", required = true, add = complete::bounds())]
        metabolites: Vec<String>,
        /// Michaelis-Menten uptake, e.g. `EX_glc__D_e=10:0.015` (vmax mmol/gDW/h : Km mM).
        #[arg(long = "uptake", value_name = "EXCHANGE=VMAX:KM", add = complete::bounds())]
        uptakes: Vec<String>,
        /// Time step (h).
        #[arg(value_parser = number, allow_negative_numbers = true, long, default_value_t = 0.1)]
        step: f64,
        /// End time (h).
        #[arg(value_parser = number, allow_negative_numbers = true, long, default_value_t = 10.0)]
        until: f64,
    },
    /// E-Flux: bounds scaled by expression, relative to the most expressed reaction.
    #[command(after_help = examples::EFLUX)]
    Eflux {
        #[command(flatten)]
        input: Input,
        #[command(flatten)]
        expression: ExpressionInput,
        /// Divide reaction values by `max`, a percentile (`p95`) or a number.
        #[arg(long, default_value = "max", value_parser = parse_normalize)]
        normalize: Normalize,
        /// Return the optimal fluxes with the least total flux.
        #[arg(long)]
        pfba: bool,
        /// List every reaction, not only those that carry flux.
        #[arg(long)]
        all: bool,
    },
    /// GIMME: least flux through lowly expressed reactions, near the optimum.
    #[command(after_help = examples::GIMME)]
    Gimme {
        #[command(flatten)]
        input: Input,
        #[command(flatten)]
        expression: ExpressionInput,
        /// Reactions expressed below this are penalized (default: the median reaction value).
        #[arg(value_parser = number, allow_negative_numbers = true, long)]
        threshold: Option<f64>,
        /// Fraction of the optimum to keep.
        #[arg(value_parser = number, allow_negative_numbers = true, long, default_value_t = 0.9)]
        fraction: f64,
        /// List every reaction, not only those that carry flux.
        #[arg(long)]
        all: bool,
    },
    /// iMAT: fluxes agreeing with the most high/low expression calls (a MILP).
    #[command(after_help = examples::IMAT)]
    Imat {
        #[command(flatten)]
        input: Input,
        #[command(flatten)]
        expression: ExpressionInput,
        /// Reactions expressed at most this should carry no flux (default: the 25th percentile).
        #[arg(value_parser = number, allow_negative_numbers = true, long)]
        low: Option<f64>,
        /// Reactions expressed at least this should carry flux (default: the 75th percentile).
        #[arg(value_parser = number, allow_negative_numbers = true, long)]
        high: Option<f64>,
        /// The least flux of an active reaction.
        #[arg(value_parser = number, allow_negative_numbers = true, long, default_value_t = 1.0)]
        epsilon: f64,
        /// List every reaction, not only those that carry flux.
        #[arg(long)]
        all: bool,
        /// Stop after this many seconds and report the best solution found.
        #[arg(value_parser = number, allow_negative_numbers = true, long, value_name = "SECONDS")]
        time_limit: Option<f64>,
    },
    /// Write the model as COBRA JSON, SBML or a MATLAB file, by the output extension.
    #[command(after_help = examples::CONVERT)]
    Convert {
        #[command(flatten)]
        input: Input,
        /// Output file (.json, .xml, .sbml or .mat).
        out: PathBuf,
    },
}

#[derive(Clone, Copy, PartialEq)]
enum Format {
    Pretty,
    Tsv,
    Json,
}

/// What an analysis reports beside its fluxes.
#[derive(Default)]
struct Report {
    /// Values beside the objective: JSON keys, `# key` lines in TSV, fields
    /// in a terminal (lists only in JSON).
    fields: Vec<(&'static str, Value)>,
    /// A label per reaction, flagged if it deserves attention: a note in a
    /// terminal, and a TSV column named `column`.
    labels: Vec<(usize, &'static str, bool)>,
    column: Option<&'static str>,
    /// How expression data matched the model's genes.
    coverage: Option<Coverage>,
}

/// Reads an expression file, with a warning if none of its genes is in the
/// model.
fn read_expression(m: &Model, e: &ExpressionInput, err: Style) -> Result<(Expression, Coverage), Error> {
    let expr = Expression::read(&e.expression)?;
    let c = expr.coverage(m);
    if c.matched == 0 {
        eprintln!("{} no gene of the model has a value in {}", err.yellow("warning:"), e.expression.display());
    }
    Ok((expr, c))
}

struct Out<W: Write> {
    w: W,
    format: Format,
    style: Style,
}

fn read(input: &Input, err: Style) -> Result<Model, Error> {
    let (model, warnings) = fluxome::io::read_with_warnings(&input.model)?;
    const SHOWN: usize = 5;
    for w in warnings.iter().take(SHOWN) {
        eprintln!("{} {w}", err.yellow("warning:"));
    }
    if warnings.len() > SHOWN {
        eprintln!("{} {} more warnings from reading the model", err.yellow("warning:"), warnings.len() - SHOWN);
    }
    let mut model = with_bounds(model, &input.bounds)?;
    model = without(model, &input.knockout)?;
    if let Some(spec) = &input.objective {
        let terms = spec
            .split(',')
            .map(|term| {
                let (id, c) = term.split_once('=').unwrap_or((term, "1"));
                let c = c.trim().parse::<f64>().map_err(|_| Error::Model(format!("bad coefficient in --objective {term:?}")))?;
                Ok((id.trim().to_string(), c))
            })
            .collect::<Result<Vec<_>, Error>>()?;
        model.set_objective(terms, !input.minimize)?;
    } else if input.minimize {
        model.maximize = false;
    }
    Ok(model)
}

/// `model` with `--bounds` applied: `REACTION=LO:HI`, either side empty to
/// keep the model's.
fn with_bounds(mut model: Model, specs: &[String]) -> Result<Model, Error> {
    let mut seen = std::collections::HashSet::new();
    for spec in specs {
        let bad = || Error::Model(format!("--bounds {spec:?}: expected REACTION=LO:HI, e.g. EX_o2_e=0:1000"));
        let (id, range) = spec.split_once('=').ok_or_else(bad)?;
        let (lo, hi) = range.split_once(':').ok_or_else(bad)?;
        let j = model.require_reaction(id.trim())?;
        if !seen.insert(j) {
            return Err(Error::Model(format!("--bounds sets {:?} twice", id.trim())));
        }
        let r = &mut model.reactions[j];
        let side = |s: &str, keep: f64| match s.trim() {
            "" => Ok(keep),
            s => s.parse::<f64>().ok().filter(|x| !x.is_nan()).ok_or_else(bad),
        };
        let (lo, hi) = (side(lo, r.lower_bound)?, side(hi, r.upper_bound)?);
        if lo > hi || lo == f64::INFINITY || hi == f64::NEG_INFINITY {
            return Err(Error::Model(format!("--bounds {spec:?}: no flux is at least {lo} and at most {hi}")));
        }
        (r.lower_bound, r.upper_bound) = (lo, hi);
    }
    Ok(model)
}

/// `model` with `--knockout` applied: each id is a gene or a reaction.
fn without(model: Model, ids: &[String]) -> Result<Model, Error> {
    let (mut genes, mut reactions) = (Vec::new(), Vec::new());
    for id in ids.iter().map(|s| s.trim()).filter(|s| !s.is_empty()) {
        match (model.gene_index(id), model.reaction_index(id)) {
            (Some(_), Some(_)) => return Err(Error::Model(format!("--knockout {id:?} is both a gene and a reaction"))),
            (Some(_), None) => genes.push(id),
            (None, Some(_)) => reactions.push(id),
            (None, None) => {
                let suggestion = closest([model.require_gene(id), model.require_reaction(id)]);
                return Err(Error::NotFound { kind: "gene or reaction", id: id.to_string(), suggestion });
            }
        }
    }
    let model = if genes.is_empty() { model } else { model.without_genes(genes)? };
    Ok(if reactions.is_empty() { model } else { model.without_reactions(reactions)? })
}

/// The first id suggested by lookups that failed.
fn closest(lookups: impl IntoIterator<Item = Result<usize, Error>>) -> Option<String> {
    lookups.into_iter().find_map(|r| match r {
        Err(Error::NotFound { suggestion, .. }) => suggestion,
        _ => None,
    })
}

/// `maximize BIOMASS_Ecoli_core_w_GAM`, or the weighted sum.
fn objective_text(m: &Model) -> String {
    let terms: Vec<String> = m
        .reactions
        .iter()
        .filter(|r| r.objective_coefficient != 0.0)
        .map(|r| if r.objective_coefficient == 1.0 { r.id.clone() } else { format!("{} {}", r.objective_coefficient, r.id) })
        .collect();
    let sense = if m.maximize { "maximize" } else { "minimize" };
    if terms.is_empty() { format!("{sense} nothing (no objective)") } else { format!("{sense} {}", terms.join(" + ")) }
}

/// A reaction, metabolite or gene of a model, by index.
#[derive(Clone, Copy)]
enum Item {
    Reaction(usize),
    Metabolite(usize),
    Gene(usize),
}

impl Item {
    /// Everything with this id (an id may name both a gene and a reaction).
    fn all(m: &Model, id: &str) -> Vec<Item> {
        [m.reaction_index(id).map(Item::Reaction), m.metabolite_index(id).map(Item::Metabolite), m.gene_index(id).map(Item::Gene)]
            .into_iter()
            .flatten()
            .collect()
    }

    /// The one item with this id, or an error suggesting the closest id.
    fn of(m: &Model, id: &str) -> Result<Item, Error> {
        match Item::all(m, id)[..] {
            [x] => Ok(x),
            [] => {
                let suggestion = closest([m.require_reaction(id), m.require_metabolite(id), m.require_gene(id)]);
                Err(Error::NotFound { kind: "reaction, metabolite or gene", id: id.to_string(), suggestion })
            }
            _ => Err(Error::Model(format!("{id:?} names more than one of a reaction, a metabolite and a gene"))),
        }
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
            Item::Reaction(j) => &m.reactions[j].id,
            Item::Metabolite(i) => &m.metabolites[i].id,
            Item::Gene(g) => &m.genes[g].id,
        }
    }

    fn name(self, m: &Model) -> &str {
        match self {
            Item::Reaction(j) => &m.reactions[j].name,
            Item::Metabolite(i) => &m.metabolites[i].name,
            Item::Gene(g) => &m.genes[g].name,
        }
    }

    /// The reactions a metabolite or gene takes part in.
    fn reactions(self, m: &Model) -> Vec<usize> {
        let uses = |j: usize| match self {
            Item::Reaction(_) => false,
            Item::Metabolite(i) => m.reactions[j].metabolites.iter().any(|&(k, _)| k == i),
            Item::Gene(g) => m.reactions[j].gpr.as_ref().is_some_and(|r| r.genes().contains(&g)),
        };
        (0..m.num_reactions()).filter(|&j| uses(j)).collect()
    }

    /// Field name and value, as shown and in TSV.
    fn fields(self, m: &Model) -> Vec<(&'static str, String)> {
        let mut f = Vec::new();
        match self {
            Item::Reaction(j) => {
                let r = &m.reactions[j];
                f.push(("equation", m.equation(j).unwrap_or_default()));
                f.push(("bounds", format!("{} to {}", short(r.lower_bound), short(r.upper_bound))));
                f.push(("genes", m.gene_rule(j)));
                f.push(("subsystem", r.subsystem.clone()));
                if r.objective_coefficient != 0.0 {
                    f.push(("objective", r.objective_coefficient.to_string()));
                }
            }
            Item::Metabolite(i) => {
                let x = &m.metabolites[i];
                f.push(("compartment", x.compartment.clone()));
                f.push(("formula", x.formula.clone().unwrap_or_default()));
                f.push(("charge", x.charge.map_or(String::new(), |c| c.to_string())));
            }
            Item::Gene(_) => {}
        }
        f.retain(|(_, v)| !v.is_empty());
        f
    }

    fn json(self, m: &Model) -> Value {
        let mut o = json!({"kind": self.kind(), "id": self.id(m), "name": self.name(m)});
        let map = o.as_object_mut().expect("an object");
        match self {
            Item::Reaction(j) => {
                let r = &m.reactions[j];
                map.insert("equation".into(), json!(m.equation(j).unwrap_or_default()));
                // null: unbounded
                let finite = |v: f64| if v.is_finite() { json!(v) } else { Value::Null };
                map.insert("lower_bound".into(), finite(r.lower_bound));
                map.insert("upper_bound".into(), finite(r.upper_bound));
                map.insert("gene_rule".into(), json!(m.gene_rule(j)));
                map.insert("subsystem".into(), json!(r.subsystem));
                // + 0.0: no -0
                map.insert("objective_coefficient".into(), json!(r.objective_coefficient + 0.0));
            }
            Item::Metabolite(i) => {
                let x = &m.metabolites[i];
                map.insert("compartment".into(), json!(x.compartment));
                map.insert("formula".into(), json!(x.formula));
                map.insert("charge".into(), json!(x.charge));
            }
            Item::Gene(_) => {}
        }
        if !matches!(self, Item::Reaction(_)) {
            let ids: Vec<&str> = self.reactions(m).into_iter().map(|j| m.reactions[j].id.as_str()).collect();
            map.insert("reactions".into(), json!(ids));
        }
        o
    }
}

impl<W: Write> Out<W> {
    /// Reactions, metabolites and genes whose id or name contains `query`:
    /// exact ids first, then ids starting with it, then the rest.
    fn find(&mut self, m: &Model, query: &str) -> std::io::Result<()> {
        let q = query.to_lowercase();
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
        let equation = |x: Item| match x {
            Item::Reaction(j) => m.equation(j).unwrap_or_default(),
            _ => String::new(),
        };
        match self.format {
            Format::Json => {
                let matches: Vec<Value> = hits
                    .iter()
                    .map(|&(_, x)| {
                        let mut o = json!({"kind": x.kind(), "id": x.id(m), "name": x.name(m)});
                        if let Item::Reaction(_) = x {
                            o["equation"] = json!(equation(x));
                        }
                        o
                    })
                    .collect();
                writeln!(self.w, "{}", json!({"matches": matches}))
            }
            Format::Tsv => {
                writeln!(self.w, "kind\tid\tname\tequation")?;
                for &(_, x) in &hits {
                    writeln!(self.w, "{}\t{}\t{}\t{}", x.kind(), x.id(m), x.name(m), equation(x))?;
                }
                Ok(())
            }
            Format::Pretty => {
                let s = self.style;
                if hits.is_empty() {
                    return writeln!(self.w, "{}", s.dim(&format!("nothing in {} matches {query:?}", m.id)));
                }
                let mut t = Table::new(&[("", Align::Left), ("id", Align::Left), ("name", Align::Left), ("", Align::Left)]);
                for &(_, x) in &hits {
                    t.row(vec![s.dim(x.kind()), x.id(m).to_string(), x.name(m).to_string(), s.dim(&equation(x))]);
                }
                write!(self.w, "{}", t.render(s))
            }
        }
    }

    fn show(&mut self, m: &Model, items: &[Item]) -> std::io::Result<()> {
        match self.format {
            Format::Json => {
                let items: Vec<Value> = items.iter().map(|x| x.json(m)).collect();
                writeln!(self.w, "{}", json!({"items": items}))
            }
            Format::Tsv => {
                writeln!(self.w, "id\tfield\tvalue")?;
                for &x in items {
                    let id = x.id(m);
                    writeln!(self.w, "{id}\tkind\t{}", x.kind())?;
                    writeln!(self.w, "{id}\tname\t{}", x.name(m))?;
                    for (k, v) in x.fields(m) {
                        writeln!(self.w, "{id}\t{k}\t{v}")?;
                    }
                    for j in x.reactions(m) {
                        writeln!(self.w, "{id}\treaction\t{}", m.reactions[j].id)?;
                    }
                }
                Ok(())
            }
            Format::Pretty => {
                let s = self.style;
                for (k, &x) in items.iter().enumerate() {
                    if k > 0 {
                        writeln!(self.w)?;
                    }
                    let name = x.name(m);
                    writeln!(
                        self.w,
                        "{}  {}",
                        s.bold(x.id(m)),
                        s.dim(&format!("{}{}", x.kind(), if name.is_empty() { String::new() } else { format!(" · {name}") }))
                    )?;
                    write!(self.w, "{}", fields(s, &x.fields(m)))?;
                    let reactions = x.reactions(m);
                    if !reactions.is_empty() {
                        let mut t = Table::new(&[("reaction", Align::Left), ("equation", Align::Left)]);
                        for j in reactions {
                            t.row(vec![m.reactions[j].id.clone(), s.dim(&m.equation(j).unwrap_or_default())]);
                        }
                        write!(self.w, "{}", t.render(s))?;
                    }
                }
                Ok(())
            }
        }
    }

    /// The first lines of pretty output: model and objective.
    fn title(&mut self, m: &Model, extra: &str) -> std::io::Result<()> {
        let s = self.style;
        writeln!(self.w, "{}  {}{extra}", s.bold(&m.id), s.dim(&objective_text(m)))
    }

    fn check(&mut self, m: &Model, report: &QualityReport, all: bool) -> std::io::Result<()> {
        match self.format {
            Format::Json => {
                let findings: Vec<Value> = report
                    .iter()
                    .map(|f| {
                        json!({"id": f.id, "title": f.title, "verdict": f.verdict().to_string(), "score": f.score,
                               "summary": f.summary, "items": f.items})
                    })
                    .collect();
                writeln!(self.w, "{}", json!({"model": m.id, "score": report.score(), "checks": findings}))
            }
            Format::Tsv => {
                writeln!(self.w, "# score\t{}", report.score())?;
                writeln!(self.w, "check\tverdict\tscore\tsummary\titems")?;
                for f in report.iter() {
                    let score = f.score.map_or(String::new(), |x| x.to_string());
                    writeln!(self.w, "{}\t{}\t{score}\t{}\t{}", f.id, f.verdict(), f.summary, f.items.join("; "))?;
                }
                Ok(())
            }
            Format::Pretty => {
                let s = self.style;
                let score = format!("{:.0}%", 100.0 * report.score());
                writeln!(self.w, "{}  {} {}", s.bold(&m.id), s.dim("score"), s.bold(&score))?;
                let width = report.iter().map(|f| f.title.chars().count()).max().unwrap_or(0);
                for f in report.iter() {
                    let mark = match f.verdict() {
                        Verdict::Pass => s.green("✓"),
                        Verdict::Warn => s.yellow("!"),
                        Verdict::Fail => s.red("✗"),
                        Verdict::Info => s.dim("·"),
                    };
                    let pad = " ".repeat(width - f.title.chars().count());
                    writeln!(self.w, "  {mark} {}{pad}  {}", f.title, s.dim(&f.summary))?;
                    if f.verdict() == Verdict::Pass || (f.verdict() == Verdict::Info && !all) {
                        continue;
                    }
                    let shown = if all { f.items.len() } else { f.items.len().min(5) };
                    for item in &f.items[..shown] {
                        writeln!(self.w, "      {item}")?;
                    }
                    if shown < f.items.len() {
                        writeln!(self.w, "      {}", s.dim(&format!("… and {} more (--all lists them)", f.items.len() - shown)))?;
                    }
                }
                Ok(())
            }
        }
    }

    fn info(&mut self, m: &Model) -> std::io::Result<()> {
        let boundary = m.reactions.iter().filter(|r| r.is_boundary()).count();
        // open uptakes: boundary reactions that can run backwards (import)
        let medium: Vec<(&str, f64)> = m
            .reactions
            .iter()
            .filter(|r| r.is_boundary() && r.lower_bound < 0.0)
            .map(|r| (r.id.as_str(), -r.lower_bound))
            .collect();
        match self.format {
            Format::Json => {
                let medium: Map<String, Value> = medium.iter().map(|(id, v)| (id.to_string(), json!(v))).collect();
                writeln!(
                    self.w,
                    "{}",
                    json!({"id": m.id, "metabolites": m.num_metabolites(), "reactions": m.num_reactions(),
                       "boundary_reactions": boundary, "genes": m.num_genes(), "constraints": m.constraints.len(),
                       "compartments": m.compartments.iter().map(|c| &c.id).collect::<Vec<_>>(),
                       "objective": objective_text(m), "medium": medium})
                )
            }
            Format::Tsv => {
                writeln!(self.w, "id\t{}", m.id)?;
                writeln!(self.w, "metabolites\t{}", m.num_metabolites())?;
                writeln!(self.w, "reactions\t{}", m.num_reactions())?;
                writeln!(self.w, "boundary_reactions\t{boundary}")?;
                writeln!(self.w, "genes\t{}", m.num_genes())?;
                writeln!(self.w, "constraints\t{}", m.constraints.len())?;
                writeln!(self.w, "objective\t{}", objective_text(m))?;
                for (id, v) in &medium {
                    writeln!(self.w, "medium\t{id}\t{v}")?;
                }
                Ok(())
            }
            Format::Pretty => {
                let s = self.style;
                writeln!(
                    self.w,
                    "{}{}",
                    s.bold(&m.id),
                    if m.name.is_empty() { String::new() } else { format!("  {}", s.dim(&m.name)) }
                )?;
                let mut size = format!(
                    "{} reactions ({boundary} boundary) · {} metabolites · {} genes · {} compartments",
                    m.num_reactions(),
                    m.num_metabolites(),
                    m.num_genes(),
                    m.compartments.len()
                );
                if !m.constraints.is_empty() {
                    size += &format!(" · {} constraints", m.constraints.len());
                }
                writeln!(self.w, "  {size}")?;
                // 1000 is the COBRA convention for "unlimited"
                let (open, limited): (Vec<_>, Vec<_>) = medium.iter().partition(|(_, v)| *v >= 1000.0);
                let mut uptakes: Vec<String> =
                    limited.iter().map(|(id, v)| format!("{id} {}", s.dim(&format!("≤ {}", short(*v))))).collect();
                if !open.is_empty() {
                    let names: Vec<&str> = open.iter().map(|(id, _)| *id).collect();
                    uptakes.push(format!("{} {}", s.dim("open:"), names.join(", ")));
                }
                let medium = if uptakes.is_empty() { "nothing can be taken up".into() } else { uptakes.join(" · ") };
                write!(self.w, "{}", fields(s, &[("objective", objective_text(m)), ("medium", medium)]))
            }
        }
    }

    fn dfba(&mut self, run: &fluxome::analysis::dfba::DfbaRun) -> std::io::Result<()> {
        match self.format {
            Format::Json => {
                let points: Vec<Value> = run
                    .points
                    .iter()
                    .map(|p| {
                        let conc: Map<String, Value> =
                            run.exchanges.iter().zip(&p.concentrations).map(|(e, c)| (e.clone(), json!(c))).collect();
                        json!({"time": p.time, "biomass": p.biomass, "growth": if p.growth.is_nan() { Value::Null } else { json!(p.growth) }, "concentrations": conc})
                    })
                    .collect();
                writeln!(self.w, "{}", json!({"points": points}))
            }
            Format::Tsv => {
                writeln!(self.w, "time\tbiomass\tgrowth\t{}", run.exchanges.join("\t"))?;
                for p in &run.points {
                    let conc: Vec<String> = p.concentrations.iter().map(|c| c.to_string()).collect();
                    writeln!(self.w, "{}\t{}\t{}\t{}", p.time, p.biomass, p.growth, conc.join("\t"))?;
                }
                Ok(())
            }
            Format::Pretty => {
                let s = self.style;
                let mut header = vec![("time (h)", Align::Right), ("biomass", Align::Right), ("growth", Align::Right)];
                header.extend(run.exchanges.iter().map(|e| (e.as_str(), Align::Right)));
                let mut t = Table::new(&header);
                // about 20 rows, always with the last
                let every = run.points.len().div_ceil(20).max(1);
                for (i, p) in run.points.iter().enumerate() {
                    if i % every != 0 && i + 1 != run.points.len() {
                        continue;
                    }
                    let mut row = vec![
                        format!("{:.2}", p.time),
                        num(p.biomass),
                        if p.growth.is_nan() { s.dim("-") } else { num(p.growth) },
                    ];
                    row.extend(p.concentrations.iter().map(|&c| num(c)));
                    t.row(row);
                }
                write!(self.w, "{}", t.render(s))
            }
        }
    }

    fn summary(&mut self, m: &Model, sol: &Solution) -> std::io::Result<()> {
        let summary = m.summary(sol);
        let sides = [("uptake", &summary.uptake), ("secretion", &summary.secretion)];
        match self.format {
            Format::Json => {
                let side = |v: &[fluxome::Exchange]| -> Vec<Value> {
                    v.iter()
                        .map(|e| {
                            json!({"metabolite": e.metabolite, "reaction": e.reaction, "rate": e.rate,
                                        "carbons": e.carbons, "carbon_share": e.carbon_share})
                        })
                        .collect()
                };
                writeln!(
                    self.w,
                    "{}",
                    json!({"objective": summary.objective, "uptake": side(&summary.uptake), "secretion": side(&summary.secretion)})
                )
            }
            Format::Tsv => {
                writeln!(self.w, "# objective\t{}", summary.objective)?;
                writeln!(self.w, "direction\tmetabolite\treaction\trate\tcarbon_share")?;
                for (dir, side) in sides {
                    for e in side {
                        let share = e.carbon_share.map_or(String::new(), |x| x.to_string());
                        writeln!(self.w, "{dir}\t{}\t{}\t{}\t{share}", e.metabolite, e.reaction, e.rate)?;
                    }
                }
                Ok(())
            }
            Format::Pretty => {
                let s = self.style;
                self.title(m, "")?;
                writeln!(self.w)?;
                write!(self.w, "{}", fields(s, &[("objective", s.bold(&num(summary.objective)))]))?;
                for (dir, side) in sides {
                    writeln!(self.w)?;
                    let mut t =
                        Table::new(&[(dir, Align::Left), ("rate", Align::Right), ("C", Align::Right), ("reaction", Align::Left)]);
                    for e in side {
                        let share = e.carbon_share.filter(|x| *x > 0.0).map_or(String::new(), |x| format!("{:.1}%", 100.0 * x));
                        t.row(vec![e.metabolite.clone(), num(e.rate), share, s.dim(&e.reaction)]);
                    }
                    write!(self.w, "{}", t.render(s))?;
                }
                Ok(())
            }
        }
    }

    fn fluxes(&mut self, m: &Model, sol: &Solution, all: bool, report: &Report) -> std::io::Result<()> {
        let label = |j: usize| report.labels.iter().find(|l| l.0 == j);
        match self.format {
            Format::Json => {
                let fluxes: Map<String, Value> = sol.iter().map(|(id, v)| (id.to_string(), json!(v))).collect();
                let mut out = json!({"objective": sol.objective, "fluxes": fluxes});
                for (k, v) in &report.fields {
                    out[*k] = v.clone();
                }
                if let Some(c) = &report.coverage {
                    out["genes"] = json!({"with_data": c.matched, "missing": c.missing.len(), "unknown_ids": c.unknown});
                }
                writeln!(self.w, "{out}")
            }
            Format::Tsv => {
                writeln!(self.w, "# objective\t{}", sol.objective)?;
                for (k, v) in report.fields.iter().filter(|(_, v)| !v.is_array()) {
                    writeln!(self.w, "# {k}\t{}", v.as_str().map_or_else(|| v.to_string(), String::from))?;
                }
                if let Some(c) = &report.coverage {
                    writeln!(self.w, "# genes_with_data\t{}", c.matched)?;
                    writeln!(self.w, "# genes_missing\t{}", c.missing.len())?;
                    writeln!(self.w, "# unknown_genes\t{}", c.unknown.len())?;
                }
                match report.column {
                    Some(c) => writeln!(self.w, "reaction\tflux\t{c}")?,
                    None => writeln!(self.w, "reaction\tflux")?,
                }
                for (j, (id, v)) in sol.iter().enumerate() {
                    match report.column {
                        Some(_) => writeln!(self.w, "{id}\t{v}\t{}", label(j).map_or("", |l| l.1))?,
                        None => writeln!(self.w, "{id}\t{v}")?,
                    }
                }
                Ok(())
            }
            Format::Pretty => {
                let s = self.style;
                self.title(m, "")?;
                writeln!(self.w)?;
                let mut rows = vec![("objective".to_string(), s.bold(&num(sol.objective)))];
                for (k, v) in report.fields.iter().filter(|(_, v)| !v.is_array()) {
                    let text = match v {
                        Value::Number(n) if n.is_u64() => n.to_string(),
                        Value::Number(n) => num(n.as_f64().unwrap_or(f64::NAN)),
                        Value::String(t) => t.clone(),
                        v => v.to_string(),
                    };
                    rows.push((k.replace('_', " "), text));
                }
                if let Some(c) = &report.coverage {
                    let mut text = format!("{} of {} genes", c.matched, m.num_genes());
                    if !c.unknown.is_empty() {
                        text += &s.dim(&format!(
                            " · {} {} not in the model, ignored",
                            c.unknown.len(),
                            if c.unknown.len() == 1 { "id" } else { "ids" }
                        ));
                    }
                    rows.push(("expression".into(), text));
                }
                let rows: Vec<(&str, String)> = rows.iter().map(|(k, v)| (k.as_str(), v.clone())).collect();
                write!(self.w, "{}", fields(s, &rows))?;
                writeln!(self.w)?;
                let mut rows: Vec<(usize, &str, f64)> =
                    sol.iter().enumerate().filter(|(_, (_, v))| all || v.abs() > 1e-9).map(|(j, (id, v))| (j, id, v)).collect();
                if !all {
                    // largest fluxes first
                    rows.sort_by(|a, b| b.2.abs().total_cmp(&a.2.abs()));
                }
                let mut t = Table::new(&[("reaction", Align::Left), ("flux", Align::Right), ("", Align::Left)]);
                for &(j, id, v) in &rows {
                    let note = match label(j) {
                        Some(&(_, l, true)) => s.yellow(l),
                        Some(&(_, l, false)) => s.dim(l),
                        None if m.reactions[j].is_boundary() && v < 0.0 => s.cyan("uptake"),
                        None => String::new(),
                    };
                    t.row(vec![id.to_string(), if v.abs() < 5e-5 { s.dim(&num(v)) } else { num(v) }, note]);
                }
                write!(self.w, "{}", t.render(s))?;
                if !all {
                    let note = format!("{} of {} reactions carry flux · --all lists every one", rows.len(), m.num_reactions());
                    writeln!(self.w, "\n  {}", s.dim(&note))?;
                }
                Ok(())
            }
        }
    }

    fn ranges(&mut self, m: &Model, r: &fluxome::FvaResult, fraction: f64) -> std::io::Result<()> {
        match self.format {
            Format::Json => {
                let ranges: Map<String, Value> = r.iter().map(|(id, lo, hi)| (id.to_string(), json!([lo, hi]))).collect();
                writeln!(self.w, "{}", json!({"objective": r.optimum, "fraction": fraction, "ranges": ranges}))
            }
            Format::Tsv => {
                writeln!(self.w, "# objective\t{}", r.optimum)?;
                writeln!(self.w, "reaction\tminimum\tmaximum")?;
                for (id, lo, hi) in r.iter() {
                    writeln!(self.w, "{id}\t{lo}\t{hi}")?;
                }
                Ok(())
            }
            Format::Pretty => {
                let s = self.style;
                let at = if fraction == 1.0 {
                    "at the optimum".to_string()
                } else {
                    format!("within {}% of the optimum", 100.0 * fraction)
                };
                self.title(m, "")?;
                writeln!(self.w)?;
                writeln!(self.w, "  {}  {}  {}", s.dim("objective"), s.bold(&num(r.optimum)), s.dim(&format!("ranges {at}")))?;
                writeln!(self.w)?;
                let mut t = Table::new(&[
                    ("reaction", Align::Left),
                    ("minimum", Align::Right),
                    ("maximum", Align::Right),
                    ("", Align::Left),
                ]);
                for (id, lo, hi) in r.iter() {
                    let note = if (hi - lo).abs() < 1e-6 * hi.abs().max(1.0) {
                        s.dim("fixed")
                    } else if lo < 0.0 && hi > 0.0 {
                        s.dim("either direction")
                    } else {
                        String::new()
                    };
                    t.row(vec![id.to_string(), num(lo), num(hi), note]);
                }
                write!(self.w, "{}", t.render(s))
            }
        }
    }

    fn samples(&mut self, m: &Model, s: &Samples, thinning: usize, seed: u64, fraction: Option<f64>) -> std::io::Result<()> {
        let ids = s.reaction_ids();
        match self.format {
            Format::Json => {
                let rows: Vec<&[f64]> = s.iter().collect();
                writeln!(self.w, "{}", json!({"reactions": ids.iter().collect::<Vec<_>>(), "samples": rows}))
            }
            Format::Tsv => {
                writeln!(self.w, "{}", ids.iter().collect::<Vec<_>>().join("\t"))?;
                for v in s {
                    let row: Vec<String> = v.iter().map(|x| x.to_string()).collect();
                    writeln!(self.w, "{}", row.join("\t"))?;
                }
                Ok(())
            }
            Format::Pretty => {
                let st = self.style;
                self.title(m, "")?;
                writeln!(self.w)?;
                let space = match fraction {
                    Some(f) => format!("objective within {}% of the optimum", 100.0 * f),
                    None => "whole feasible space".into(),
                };
                let rows = [
                    ("samples", st.bold(&s.num_samples().to_string())),
                    ("space", space),
                    ("walk", format!("OptGP, thinning {thinning}, seed {seed}")),
                ];
                write!(self.w, "{}", fields(st, &rows))?;
                writeln!(self.w)?;
                let mut t = Table::new(&[
                    ("reaction", Align::Left),
                    ("mean", Align::Right),
                    ("sd", Align::Right),
                    ("5%", Align::Right),
                    ("50%", Align::Right),
                    ("95%", Align::Right),
                ]);
                let stat = |r: fluxome::Result<f64>| num(r.expect("a sampled reaction"));
                for id in ids.iter() {
                    let sd = s.std_dev(id).expect("a sampled reaction");
                    let sd = if sd.abs() < 5e-5 { st.dim(&num(sd)) } else { num(sd) };
                    t.row(vec![
                        id.to_string(),
                        stat(s.mean(id)),
                        sd,
                        stat(s.quantile(id, 0.05)),
                        stat(s.quantile(id, 0.5)),
                        stat(s.quantile(id, 0.95)),
                    ]);
                }
                write!(self.w, "{}", t.render(st))
            }
        }
    }

    fn envelope(&mut self, m: &Model, e: &EnvelopeResult) -> std::io::Result<()> {
        let xs = e.x_ids();
        let opt = |v: Option<f64>| v.map_or(Value::Null, |v| json!(v));
        match self.format {
            Format::Json => {
                let points: Vec<Value> = e
                    .iter()
                    .map(|p| {
                        json!({"x": p.x, "minimum": opt(p.min), "maximum": opt(p.max),
                               "carbon_yield_minimum": opt(p.carbon_yield_min), "carbon_yield_maximum": opt(p.carbon_yield_max)})
                    })
                    .collect();
                let out = json!({"target": e.target_id(), "x": xs, "carbon_sources": e.carbon_source_ids(), "points": points});
                writeln!(self.w, "{out}")
            }
            Format::Tsv => {
                let cell = |v: Option<f64>| v.map_or_else(|| "NA".into(), |v| v.to_string());
                writeln!(self.w, "# target\t{}", e.target_id())?;
                writeln!(self.w, "# carbon_sources\t{}", e.carbon_source_ids().join(","))?;
                writeln!(self.w, "{}\tminimum\tmaximum\tcarbon_yield_minimum\tcarbon_yield_maximum", xs.join("\t"))?;
                for p in e {
                    let x: Vec<String> = p.x.iter().map(|v| v.to_string()).collect();
                    let cells = [p.min, p.max, p.carbon_yield_min, p.carbon_yield_max].map(cell);
                    writeln!(self.w, "{}\t{}", x.join("\t"), cells.join("\t"))?;
                }
                Ok(())
            }
            Format::Pretty => {
                let s = self.style;
                self.title(m, "")?;
                writeln!(self.w)?;
                let sources = e.carbon_source_ids();
                let mut rows = vec![("target", s.bold(e.target_id())), ("x", xs.join(" × "))];
                if !sources.is_empty() {
                    rows.push(("carbon from", sources.join(", ")));
                }
                write!(self.w, "{}", fields(s, &rows))?;
                writeln!(self.w)?;
                let yields = e.iter().any(|p| p.carbon_yield_max.is_some());
                let mut header: Vec<(&str, Align)> = xs.iter().map(|x| (*x, Align::Right)).collect();
                header.extend([("minimum", Align::Right), ("maximum", Align::Right)]);
                if yields {
                    header.push(("carbon yield", Align::Right));
                }
                let mut t = Table::new(&header);
                let cell = |v: Option<f64>| v.map_or_else(|| s.dim("infeasible"), num);
                for p in e {
                    let mut row: Vec<String> = p.x.iter().map(|&v| num(v)).collect();
                    row.extend([cell(p.min), cell(p.max)]);
                    if yields {
                        row.push(match (p.carbon_yield_min, p.carbon_yield_max) {
                            (Some(a), Some(b)) if (a - b).abs() >= 5e-5 => format!("{} – {}", num(a), num(b)),
                            (_, Some(b)) => num(b),
                            _ => String::new(),
                        });
                    }
                    t.row(row);
                }
                write!(self.w, "{}", t.render(s))?;
                if let [x] = xs[..] {
                    let band: Vec<(f64, Option<(f64, f64)>)> =
                        e.iter().map(|p| (p.x[0], p.min.zip(p.max).filter(|(a, b)| a.is_finite() && b.is_finite()))).collect();
                    writeln!(self.w)?;
                    write!(self.w, "{}", band_plot(s, &band, e.target_id(), x))?;
                }
                Ok(())
            }
        }
    }

    fn plane(&mut self, m: &Model, p: &PhasePlaneResult) -> std::io::Result<()> {
        let [xa, xb] = p.x_ids();
        let opt = |v: Option<f64>| v.map_or(Value::Null, |v| json!(v));
        let finite = |v: f64| if v.is_finite() { json!(v) } else { Value::Null };
        match self.format {
            Format::Json => {
                let points: Vec<Value> =
                    p.iter().map(|q| json!({"x": q.x, "objective": opt(q.objective), "slopes": q.slopes.map(finite)})).collect();
                writeln!(self.w, "{}", json!({"x": [xa, xb], "points": points}))
            }
            Format::Tsv => {
                writeln!(self.w, "{xa}\t{xb}\tobjective\tslope_{xa}\tslope_{xb}")?;
                for q in p {
                    let z = q.objective.map_or_else(|| "NA".into(), |v| v.to_string());
                    writeln!(self.w, "{}\t{}\t{z}\t{}\t{}", q.x[0], q.x[1], q.slopes[0], q.slopes[1])?;
                }
                Ok(())
            }
            Format::Pretty => {
                let s = self.style;
                self.title(m, "")?;
                writeln!(self.w)?;
                let best = p.iter().filter_map(|q| q.objective.filter(|z| z.is_finite())).fold(f64::NEG_INFINITY, f64::max);
                write!(self.w, "{}", fields(s, &[("axes", format!("{xa} × {xb}")), ("best", s.bold(&num(best)))]))?;
                writeln!(self.w)?;
                let (na, nb) = (p.axis(0).len(), p.axis(1).len());
                let grid: Vec<Vec<Option<f64>>> = (0..na).map(|i| (0..nb).map(|j| p.at(i, j).objective).collect()).collect();
                write!(self.w, "{}", heat_map(s, &grid, p.axis(0), p.axis(1), xa, xb))
            }
        }
    }

    fn media(&mut self, m: &Model, media: &[Medium], growth: f64, fewest: bool) -> std::io::Result<()> {
        // the reactions of any of the media, in model order
        let mut ids: Vec<usize> = media.iter().flat_map(|x| x.uptakes.iter().map(|u| u.0)).collect();
        ids.sort_unstable();
        ids.dedup();
        match self.format {
            Format::Json => {
                let list: Vec<Value> = media
                    .iter()
                    .map(|x| {
                        let uptakes: Map<String, Value> = x.iter().map(|(id, v)| (id.to_string(), json!(v))).collect();
                        json!({"total": x.total(), "components": x.len(), "uptakes": uptakes})
                    })
                    .collect();
                writeln!(self.w, "{}", json!({"growth": growth, "media": list}))
            }
            Format::Tsv => {
                writeln!(self.w, "# growth\t{growth}")?;
                let names: Vec<String> = (1..=media.len()).map(|k| format!("medium_{k}")).collect();
                writeln!(self.w, "reaction\t{}", names.join("\t"))?;
                for &j in &ids {
                    let cells: Vec<String> = media.iter().map(|x| x[j].to_string()).collect();
                    writeln!(self.w, "{}\t{}", m.reactions[j].id, cells.join("\t"))?;
                }
                Ok(())
            }
            Format::Pretty => {
                let s = self.style;
                self.title(m, "")?;
                writeln!(self.w)?;
                let what = if fewest { "the number of uptakes" } else { "the total uptake" };
                let mut rows = vec![("growth", format!("≥ {}", short(growth))), ("minimizes", what.to_string())];
                if let [x] = media {
                    rows.push(("components", s.bold(&x.len().to_string())));
                    rows.push(("total uptake", num(x.total())));
                } else {
                    let size = media.first().map_or(0, Medium::len);
                    rows.push(("media", format!("{} alternatives with {size} components", media.len())));
                }
                write!(self.w, "{}", fields(s, &rows))?;
                writeln!(self.w)?;
                let names: Vec<String> =
                    if media.len() == 1 { vec!["uptake".into()] } else { (1..=media.len()).map(|k| format!("#{k}")).collect() };
                let mut header = vec![("reaction", Align::Left)];
                header.extend(names.iter().map(|n| (n.as_str(), Align::Right)));
                header.push(("", Align::Left));
                let mut t = Table::new(&header);
                for &j in &ids {
                    let r = &m.reactions[j];
                    let mut row = vec![r.id.clone()];
                    // trace elements import less than num's 4 decimals show
                    let amount = |v: f64| if v < 5e-5 { format!("{v:.1e}") } else { num(v) };
                    row.extend(media.iter().map(|x| if x.contains(j) { amount(x[j]) } else { String::new() }));
                    let met = &m.metabolites[r.metabolites[0].0];
                    row.push(s.dim(if met.name.is_empty() { &met.id } else { &met.name }));
                    t.row(row);
                }
                write!(self.w, "{}", t.render(s))
            }
        }
    }

    fn deletions(
        &mut self,
        m: &Model,
        d: &DeletionResult,
        genes: bool,
        threshold: f64,
        only_lethal: bool,
    ) -> std::io::Result<()> {
        let kind = if genes { "gene" } else { "reaction" };
        let shown: Vec<&fluxome::Deletion> = d.iter().filter(|x| !only_lethal || x.is_lethal(threshold)).collect();
        match self.format {
            Format::Json => {
                let rows: Vec<Value> = shown
                    .iter()
                    .map(|x| json!({"ids": x.ids, "objective": x.objective, "relative": x.relative, "lethal": x.is_lethal(threshold)}))
                    .collect();
                writeln!(self.w, "{}", json!({"wild_type": d.wild_type, "deletions": rows}))
            }
            Format::Tsv => {
                writeln!(self.w, "# wild_type\t{}", d.wild_type)?;
                writeln!(self.w, "{kind}\tobjective\trelative")?;
                for x in shown {
                    let z = x.objective.map_or_else(|| "infeasible".into(), |z| z.to_string());
                    let r = x.relative.map_or_else(String::new, |r| r.to_string());
                    writeln!(self.w, "{x}\t{z}\t{r}")?;
                }
                Ok(())
            }
            Format::Pretty => {
                let s = self.style;
                self.title(m, "")?;
                writeln!(self.w)?;
                write!(self.w, "{}", fields(s, &[("wild type", s.bold(&num(d.wild_type)))]))?;
                writeln!(self.w)?;
                let header = if genes { "knocks out" } else { "" };
                let mut t = Table::new(&[
                    (kind, Align::Left),
                    ("objective", Align::Right),
                    ("of wild type", Align::Right),
                    ("", Align::Left),
                    (header, Align::Left),
                ]);
                for x in &shown {
                    let (z, rel) = match (x.objective, x.relative) {
                        (Some(z), Some(r)) => (num(z), format!("{:.1}%", 100.0 * r)),
                        _ => ("infeasible".into(), String::new()),
                    };
                    let status = if x.is_lethal(threshold) { s.red("lethal") } else { String::new() };
                    let affected = if genes {
                        let names: Vec<&str> =
                            m.reactions_disabled_by(&x.indices).iter().map(|&j| m.reactions[j].id.as_str()).collect();
                        let mut text = names.iter().take(4).copied().collect::<Vec<_>>().join(" ");
                        if names.len() > 4 {
                            text += &format!(" +{}", names.len() - 4);
                        }
                        s.dim(if names.is_empty() { "nothing" } else { &text })
                    } else {
                        String::new()
                    };
                    t.row(vec![x.to_string(), z, rel, status, affected]);
                }
                write!(self.w, "{}", t.render(s))?;
                let lethal = d.iter().filter(|x| x.is_lethal(threshold)).count();
                let note = format!("{lethal} of {} deletions lethal (below {}% of the wild type)", d.len(), 100.0 * threshold);
                writeln!(self.w, "\n  {}", s.dim(&note))
            }
        }
    }
}

fn run(cli: Cli, out: &mut Out<impl Write>, err: Style) -> Result<(), Box<dyn std::error::Error>> {
    fluxome::solver::set_default_solver(cli.solver)?;
    match &cli.command {
        Command::Info { input } => out.info(&read(input, err)?)?,
        Command::Find { input, query } => out.find(&read(input, err)?, query)?,
        Command::Show { input, ids } => {
            let m = read(input, err)?;
            let items = ids.iter().map(|id| Item::of(&m, id)).collect::<Result<Vec<_>, _>>()?;
            out.show(&m, &items)?
        }
        Command::Fba { input, all, summary, loopless, geometric } => {
            let m = read(input, err)?;
            let mut sol = if *geometric { m.geometric_fba().run()? } else { m.fba()? };
            if *loopless {
                sol = m.remove_loops(&sol)?;
            }
            if *summary { out.summary(&m, &sol)? } else { out.fluxes(&m, &sol, *all, &Report::default())? }
        }
        Command::Pfba { input, fraction, all, summary, loopless } => {
            let m = read(input, err)?;
            let mut sol = m.pfba().fraction(*fraction).run()?;
            if *loopless {
                sol = m.remove_loops(&sol)?;
            }
            if *summary {
                out.summary(&m, &sol)?
            } else {
                let report = Report { fields: vec![("total_flux", json!(sol.total_flux()))], ..Report::default() };
                out.fluxes(&m, &sol, *all, &report)?
            }
        }
        Command::Fva { input, reactions, fraction, loopless } => {
            let m = read(input, err)?;
            let mut fva = m.fva().fraction(*fraction);
            if *loopless {
                fva = fva.loopless();
            }
            if !reactions.is_empty() {
                fva = fva.reactions(reactions.iter().flat_map(|r| r.split(',')));
            }
            out.ranges(&m, &fva.run()?, *fraction)?;
        }
        Command::Delete { input, ids, reactions, pairs, threshold, lethal, moma, room } => {
            let m = read(input, err)?;
            let mut scan = m.deletions();
            if *reactions {
                scan = scan.reactions();
            }
            if !ids.is_empty() {
                scan = scan.only(ids.iter().flat_map(|r| r.split(',')));
            }
            if *pairs {
                scan = scan.pairs();
            }
            if *moma {
                scan = scan.moma();
            }
            if *room {
                scan = scan.room();
            }
            out.deletions(&m, &scan.run()?, !reactions, *threshold, *lethal)?;
        }
        Command::Check { input, quick, all, strict } => {
            let m = read(input, err)?;
            let report = m.check().flux(!quick).run()?;
            out.check(&m, &report, *all)?;
            if *strict && report.iter().any(|f| f.verdict() == Verdict::Fail) {
                out.w.flush()?;
                return Err("some checks failed".into());
            }
        }
        Command::Sample { input, samples, thinning, seed, fraction } => {
            let m = read(input, err)?;
            let mut sampler = m.sample(*samples).thinning(*thinning).seed(*seed);
            if let Some(f) = fraction {
                sampler = sampler.fraction(*f);
            }
            out.samples(&m, &sampler.run()?, *thinning, *seed, *fraction)?;
        }
        Command::Gapfill { input, universal, growth, alternatives, exchanges } => {
            let m = read(input, err)?;
            let db = fluxome::read(universal)?;
            let mut fill = m.gapfill(&db).alternatives(*alternatives).exchanges(*exchanges);
            if let Some(g) = growth {
                fill = fill.growth(*g);
            }
            let solutions = fill.run()?;
            match out.format {
                Format::Json => writeln!(out.w, "{}", json!({"solutions": solutions}))?,
                Format::Tsv => {
                    writeln!(out.w, "solution\treaction\tequation")?;
                    for (k, s) in solutions.iter().enumerate() {
                        for id in s {
                            writeln!(out.w, "{}\t{id}\t{}", k + 1, db.equation(id.as_str()).unwrap_or_default())?;
                        }
                    }
                }
                Format::Pretty if solutions.iter().all(|s| s.is_empty()) => {
                    writeln!(out.w, "nothing to add: the model already reaches the objective")?;
                }
                Format::Pretty => {
                    let s = out.style;
                    for (k, sol) in solutions.iter().enumerate() {
                        writeln!(
                            out.w,
                            "{} {}",
                            s.bold(&format!("solution {}", k + 1)),
                            s.dim(&format!("({} reactions)", sol.len()))
                        )?;
                        for id in sol {
                            writeln!(out.w, "  {id}  {}", s.dim(&db.equation(id.as_str()).unwrap_or_default()))?;
                        }
                    }
                }
            }
        }
        Command::Dfba { input, biomass, metabolites, uptakes, step, until } => {
            let m = read(input, err)?;
            let mut sim = m.dfba().biomass(*biomass).step(*step).until(*until);
            for s in metabolites {
                let (id, c) = s.split_once('=').ok_or_else(|| format!("--metabolite {s:?}: expected EXCHANGE=MM"))?;
                let c: f64 = c.parse().map_err(|_| format!("--metabolite {s:?}: bad concentration"))?;
                sim = sim.metabolite(id, c);
            }
            for s in uptakes {
                let parsed = s.split_once('=').and_then(|(id, k)| {
                    let (v, km) = k.split_once(':')?;
                    Some((id, v.parse::<f64>().ok()?, km.parse::<f64>().ok()?))
                });
                let (id, vmax, km) = parsed.ok_or_else(|| format!("--uptake {s:?}: expected EXCHANGE=VMAX:KM"))?;
                sim = sim.uptake(id, vmax, km);
            }
            out.dfba(&sim.run()?)?;
        }
        Command::Eflux { input, expression, normalize, pfba, all } => {
            let m = read(input, err)?;
            let (expr, coverage) = read_expression(&m, expression, err)?;
            let mut fields = Vec::new();
            let sol = m
                .eflux(&expr)
                .rules(expression.and_op.combine(), expression.or_op.combine())
                .normalize(*normalize)
                .pfba(*pfba)
                .run()?;
            if *pfba {
                fields.push(("total_flux", json!(sol.total_flux())));
            }
            out.fluxes(&m, &sol, *all, &Report { fields, coverage: Some(coverage), ..Report::default() })?;
        }
        Command::Gimme { input, expression, threshold, fraction, all } => {
            let m = read(input, err)?;
            let (expr, coverage) = read_expression(&m, expression, err)?;
            let mut fields = Vec::new();
            let mut gimme = m.gimme(&expr).rules(expression.and_op.combine(), expression.or_op.combine()).fraction(*fraction);
            if let Some(t) = threshold {
                gimme = gimme.threshold(*t);
            }
            let r = gimme.run()?;
            fields.extend([
                ("threshold", json!(r.threshold)),
                ("inconsistency", json!(r.inconsistency)),
                ("used_below_threshold", json!(r.used_below.len())),
            ]);
            let labels = r
                .used_below
                .iter()
                .map(|(id, _)| (m.require_reaction(id.as_str()).expect("a model reaction"), "below threshold", true))
                .collect();
            out.fluxes(&m, &r.solution, *all, &Report { fields, labels, column: None, coverage: Some(coverage) })?;
        }
        Command::Imat { input, expression, low, high, epsilon, all, time_limit } => {
            let m = read(input, err)?;
            let (expr, coverage) = read_expression(&m, expression, err)?;
            let mut fields = Vec::new();
            let mut imat = m.imat(&expr).rules(expression.and_op.combine(), expression.or_op.combine()).epsilon(*epsilon);
            if let Some(l) = low {
                imat = imat.low(*l);
            }
            if let Some(h) = high {
                imat = imat.high(*h);
            }
            if let Some(t) = time_limit {
                imat = imat.time_limit(std::time::Duration::from_secs_f64(*t));
            }
            let r = imat.run()?;
            fields.extend([
                ("low", json!(r.thresholds.0)),
                ("high", json!(r.thresholds.1)),
                ("score", json!(r.score())),
                ("optimal", json!(r.solution.optimal)),
                ("high_active", json!(format!("{} of {}", r.active.len(), r.high.len()))),
                ("low_inactive", json!(format!("{} of {}", r.inactive.len(), r.low.len()))),
            ]);
            if out.format == Format::Json {
                fields.retain(|(k, _)| !k.ends_with("active"));
                fields.extend([
                    ("high_reactions", json!(r.high)),
                    ("low_reactions", json!(r.low)),
                    ("active", json!(r.active)),
                    ("inactive", json!(r.inactive)),
                ]);
            }
            let j = |id: &String| m.require_reaction(id.as_str()).expect("a model reaction");
            let mut labels: Vec<(usize, &'static str, bool)> = Vec::new();
            for id in &r.high {
                labels.push(if r.active.contains(id) { (j(id), "high", false) } else { (j(id), "high, no flux", true) });
            }
            for id in &r.low {
                labels.push(if r.inactive.contains(id) { (j(id), "low", false) } else { (j(id), "low, carries flux", true) });
            }
            out.fluxes(&m, &r.solution, *all, &Report { fields, labels, column: Some("call"), coverage: Some(coverage) })?;
        }
        Command::Envelope { input, target, x, points } => {
            let m = read(input, err)?;
            let mut envelope = m.envelope(target.as_str()).points(*points);
            if !x.is_empty() {
                envelope = envelope.x(x.iter().flat_map(|r| r.split(',')));
            }
            out.envelope(&m, &envelope.run()?)?;
        }
        Command::Plane { input, x, y, points } => {
            let m = read(input, err)?;
            out.plane(&m, &m.phase_plane(x.as_str(), y.as_str()).points(*points).run()?)?;
        }
        Command::Medium { input, growth, minimize_components, alternatives } => {
            let m = read(input, err)?;
            let search = m.minimal_medium().growth(*growth);
            let (media, fewest) = match alternatives {
                Some(k) => (search.alternatives(*k)?, true),
                None if *minimize_components => (vec![search.minimize_components().run()?], true),
                None => (vec![search.run()?], false),
            };
            out.media(&m, &media, *growth, fewest)?;
        }
        Command::Optknock { input, target, knockouts, min_growth, candidates } => {
            let m = read(input, err)?;
            let mut ok = m.optknock(target.as_str()).max_knockouts(*knockouts).min_growth(*min_growth);
            if !candidates.is_empty() {
                ok = ok.candidates(candidates.iter());
            }
            let d = ok.run()?;
            match out.format {
                Format::Json => writeln!(
                    out.w,
                    "{}",
                    json!({"knockouts": d.knockouts, "growth": d.growth, "production": d.production, "guaranteed": d.guaranteed})
                )?,
                Format::Tsv => {
                    writeln!(out.w, "# growth\t{}", d.growth)?;
                    writeln!(out.w, "# production\t{}", d.production)?;
                    writeln!(out.w, "# guaranteed\t{}", d.guaranteed)?;
                    for id in &d.knockouts {
                        writeln!(out.w, "{id}")?;
                    }
                }
                Format::Pretty => {
                    let s = out.style;
                    let kos = if d.knockouts.is_empty() { s.dim("none helps") } else { s.bold(&d.knockouts.join(", ")) };
                    let rows = [
                        ("knock out", kos),
                        ("growth", num(d.growth)),
                        (target.as_str(), format!("{} {}", num(d.production), s.dim("at most, at maximal growth"))),
                        ("guaranteed", format!("{} {}", num(d.guaranteed), s.dim("at least, at maximal growth"))),
                    ];
                    write!(out.w, "{}", fields(s, &rows))?;
                }
            }
        }
        Command::Community { models, names } => {
            let read: Vec<Model> = models.iter().map(fluxome::read).collect::<Result<_, _>>()?;
            let names: Vec<String> = if names.is_empty() {
                // file stems, made unique (`a`, `a_2`, ...)
                let mut seen: Vec<String> = Vec::new();
                for p in models {
                    let stem = p.file_stem().map_or("member".into(), |s| s.to_string_lossy().replace("__", "_"));
                    let mut name = stem.clone();
                    let mut k = 1;
                    while seen.contains(&name) {
                        k += 1;
                        name = format!("{stem}_{k}");
                    }
                    seen.push(name);
                }
                seen
            } else if names.len() == models.len() {
                names.clone()
            } else {
                return Err(format!("{} names for {} models", names.len(), models.len()).into());
            };
            let community = fluxome::Community::new(names.iter().map(String::as_str).zip(&read))?;
            let r = community.steadycom().run()?;
            match out.format {
                Format::Json => {
                    let ab: Map<String, Value> = r.abundances.iter().map(|(n, x)| (n.clone(), json!(x))).collect();
                    writeln!(out.w, "{}", json!({"growth": r.growth, "abundances": ab}))?
                }
                Format::Tsv => {
                    writeln!(out.w, "# growth\t{}", r.growth)?;
                    writeln!(out.w, "member\tabundance")?;
                    for (n, x) in &r.abundances {
                        writeln!(out.w, "{n}\t{x}")?;
                    }
                }
                Format::Pretty => {
                    let s = out.style;
                    write!(out.w, "{}", fields(s, &[("community growth", s.bold(&num(r.growth)))]))?;
                    writeln!(out.w)?;
                    let mut t = Table::new(&[("member", Align::Left), ("abundance", Align::Right)]);
                    for (n, x) in &r.abundances {
                        t.row(vec![n.clone(), format!("{:.2}%", 100.0 * x)]);
                    }
                    write!(out.w, "{}", t.render(s))?;
                }
            }
        }
        Command::Fastcc { input, out: path } => {
            let m = read(input, err)?;
            let kept = m.fastcc().run()?;
            subnetwork(out, &m, &kept, path.as_deref(), "consistent")?;
        }
        Command::Fastcore { input, core, out: path } => {
            let m = read(input, err)?;
            let mut ids = Vec::new();
            for c in core {
                match c.strip_prefix('@') {
                    Some(file) => ids.extend(
                        std::fs::read_to_string(file)?.lines().map(str::trim).filter(|l| !l.is_empty()).map(String::from),
                    ),
                    None => ids.extend(c.split(',').map(String::from)),
                }
            }
            let kept = m.fastcore(&ids).run()?;
            subnetwork(out, &m, &kept, path.as_deref(), "kept")?;
        }
        Command::Convert { input, out: path } => {
            let m = read(input, err)?;
            fluxome::io::write(&m, path)?;
            match out.format {
                Format::Json => writeln!(
                    out.w,
                    "{}",
                    json!({"wrote": path, "reactions": m.num_reactions(), "metabolites": m.num_metabolites(), "genes": m.genes.len()})
                )?,
                Format::Pretty => writeln!(out.w, "wrote {}", path.display())?,
                Format::Tsv => {}
            }
        }
    }
    out.w.flush()?;
    Ok(())
}

/// Prints the reactions a FASTCC/FASTCORE run kept and writes that
/// subnetwork to `path` if given.
fn subnetwork(
    out: &mut Out<impl Write>,
    m: &Model,
    kept: &[String],
    path: Option<&Path>,
    what: &str,
) -> Result<(), Box<dyn std::error::Error>> {
    if let Some(path) = path {
        let mut sub = m.clone();
        let drop: Vec<&str> = m.reactions.iter().map(|r| r.id.as_str()).filter(|id| !kept.iter().any(|k| k == id)).collect();
        sub.remove_reactions(drop)?;
        fluxome::io::write(&sub, path)?;
    }
    match out.format {
        Format::Json => writeln!(out.w, "{}", json!({ what: kept, "reactions": m.num_reactions() }))?,
        Format::Tsv => {
            for id in kept {
                writeln!(out.w, "{id}")?;
            }
        }
        Format::Pretty => {
            let s = out.style;
            writeln!(out.w, "{} of {} reactions {what}", s.bold(&kept.len().to_string()), m.num_reactions())?;
            if let Some(p) = path {
                writeln!(out.w, "wrote {}", p.display())?;
            }
        }
    }
    Ok(())
}

/// The error, with a `help:` line where there is something to suggest.
fn report(e: &(dyn std::error::Error + 'static), model: Option<&Path>, s: Style) {
    match e.downcast_ref::<Error>() {
        Some(Error::NotFound { kind, id, suggestion }) => {
            eprintln!("{} no {kind} {id:?}", s.red("error:"));
            match suggestion {
                Some(x) => eprintln!("  {} did you mean {}?", s.cyan("help:"), s.bold(&format!("{x:?}"))),
                None => {
                    if let Some(m) = model {
                        let word = if id.starts_with('#') { "" } else { id.as_str() };
                        eprintln!(
                            "  {} `fluxome find {} {word}` searches the model's ids and names",
                            s.cyan("help:"),
                            m.display()
                        );
                    }
                }
            }
        }
        Some(e) if e.is_infeasible() => {
            eprintln!("{} {e}: no flux distribution satisfies the bounds", s.red("error:"));
            eprintln!("  {} check the medium and fixed fluxes (such as maintenance) with `fluxome info`", s.cyan("help:"));
        }
        Some(e) if e.is_unbounded() => {
            eprintln!("{} {e}: the objective can grow without limit", s.red("error:"));
            eprintln!("  {} an uptake or internal cycle is unbounded; check for infinite bounds", s.cyan("help:"));
        }
        _ => eprintln!("{} {e}", s.red("error:")),
    }
}

/// The error as JSON, for `--json`: `{"error": {"kind": ..., "message": ...}}`
/// with the id and suggestion of an unknown id.
fn error_json(e: &(dyn std::error::Error + 'static)) -> Value {
    let fluxome = e.downcast_ref::<Error>();
    let mut o = json!({"kind": error_kind(e), "message": e.to_string()});
    if let Some(Error::NotFound { id, suggestion, .. }) = fluxome {
        o["id"] = json!(id);
        o["suggestion"] = json!(suggestion);
    }
    json!({"error": o})
}

fn error_kind(e: &(dyn std::error::Error + 'static)) -> &'static str {
    match e.downcast_ref::<Error>() {
        Some(Error::NotFound { .. }) => "not_found",
        Some(e) if e.is_infeasible() => "infeasible",
        Some(e) if e.is_unbounded() => "unbounded",
        _ => "error",
    }
}

/// 1 for errors; 3 when the problem has no optimum (infeasible or
/// unbounded), an answer about the model rather than a failure. clap uses 2
/// for usage errors.
fn exit_code(e: &(dyn std::error::Error + 'static)) -> ExitCode {
    match error_kind(e) {
        "infeasible" | "unbounded" => ExitCode::from(3),
        _ => ExitCode::FAILURE,
    }
}

fn main() -> ExitCode {
    clap_complete::CompleteEnv::with_factory(Cli::command).complete();
    let cli = match Cli::try_parse() {
        Ok(cli) => cli,
        // usage errors as JSON too, on stdout beside clap's text on stderr
        Err(e) if e.use_stderr() && std::env::args().skip(1).any(|a| a == "--json") => {
            let text = e.to_string();
            let message = text.lines().next().unwrap_or_default().trim_start_matches("error: ");
            println!("{}", json!({"error": {"kind": "usage", "message": message}}));
            e.exit()
        }
        Err(e) => e.exit(),
    };
    let stdout = std::io::stdout();
    let tty = stdout.is_terminal();
    let color = |is_tty: bool| match cli.color {
        ColorChoice::Always => true,
        ColorChoice::Never => false,
        ColorChoice::Auto => is_tty && std::env::var_os("NO_COLOR").is_none_or(|v| v.is_empty()),
    };
    let format = if cli.json {
        Format::Json
    } else if cli.tsv || !tty {
        Format::Tsv
    } else {
        Format::Pretty
    };
    let err_style = Style { color: color(std::io::stderr().is_terminal()) };
    let model = match &cli.command {
        Command::Info { input }
        | Command::Find { input, .. }
        | Command::Show { input, .. }
        | Command::Fba { input, .. }
        | Command::Pfba { input, .. }
        | Command::Fva { input, .. }
        | Command::Delete { input, .. }
        | Command::Check { input, .. }
        | Command::Gapfill { input, .. }
        | Command::Dfba { input, .. }
        | Command::Fastcc { input, .. }
        | Command::Optknock { input, .. }
        | Command::Fastcore { input, .. }
        | Command::Sample { input, .. }
        | Command::Eflux { input, .. }
        | Command::Gimme { input, .. }
        | Command::Imat { input, .. }
        | Command::Envelope { input, .. }
        | Command::Plane { input, .. }
        | Command::Medium { input, .. }
        | Command::Convert { input, .. } => input.model.clone(),
        Command::Community { models, .. } => models[0].clone(),
    };
    let progress = std::io::stderr().is_terminal().then(|| progress::Progress::start(err_style));
    let w = progress::Quiet { w: BufWriter::new(stdout.lock()), progress: progress.clone() };
    let mut out = Out { w, format, style: Style { color: color(tty) } };
    let result = run(cli, &mut out, err_style);
    if let Some(p) = &progress {
        p.stop();
    }
    match result {
        Ok(()) => ExitCode::SUCCESS,
        // e.g. piped into `head`
        Err(e) if e.downcast_ref::<std::io::Error>().is_some_and(|e| e.kind() == std::io::ErrorKind::BrokenPipe) => {
            ExitCode::SUCCESS
        }
        Err(e) => {
            report(e.as_ref(), Some(&model), err_style);
            if format == Format::Json {
                // stdout may be closed; the error is on stderr either way
                let _ = writeln!(out.w, "{}", error_json(e.as_ref())).and_then(|()| out.w.flush());
            }
            exit_code(e.as_ref())
        }
    }
}
