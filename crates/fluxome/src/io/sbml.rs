//! SBML reader for constraint-based models:
//!
//! - **Level 3 fbc** v1–v3: species `fbc:charge`/`fbc:chemicalFormula`, flux
//!   bounds as `fbc:lower/upperFluxBound` parameter references (v2+) or
//!   `fbc:listOfFluxBounds` (v1), `fbc:listOfObjectives` (the active one is
//!   used), `fbc:listOfGeneProducts` and `fbc:geneProductAssociation` trees.
//! - **Level 2 COBRA** (COBRA Toolbox, older BiGG): bounds and objective in
//!   `kineticLaw` parameters, gene rules, subsystems, formulas and charges in
//!   notes (`GENE_ASSOCIATION: ...`).
//!
//! fbc v3 user-defined constraints become [`crate::Constraint`]s when they
//! are linear in reaction fluxes; others are skipped with a warning.
//!
//! Where both are present, fbc wins. Boundary species (`boundaryCondition=
//! "true"`) are dropped from reactions, which leaves exchange reactions with
//! one metabolite. Repeated species in a reaction are summed. A reaction with
//! no bounds gets `[-1000, 1000]` if reversible (the SBML default), else
//! `[0, 1000]`. MIRIAM annotations (`rdf:resource` identifiers.org URIs) and
//! SBO terms are kept in [`crate::Annotation`]; units, rules, events and
//! kinetics are ignored.
//!
//! By default ids are cleaned up as cobrapy does: the `R_`, `M_` and `G_`
//! prefixes are stripped and `__65__`-style escapes decoded (see
//! [`SbmlOptions`]).

use std::collections::{HashMap, HashSet};

use quick_xml::events::{BytesStart, Event};
use quick_xml::{Reader, XmlVersion};

use crate::gpr::Expr;
use crate::{Annotation, Compartment, Constraint, Error, Gene, Metabolite, Model, Reaction};

#[derive(Debug, Clone)]
pub struct SbmlOptions {
    /// Strip `R_`/`M_`/`G_` prefixes from reaction, species and gene ids.
    pub strip_prefixes: bool,
    /// Decode `__NN__` escapes (decimal character codes) in ids.
    pub decode_ids: bool,
}

impl Default for SbmlOptions {
    fn default() -> Self {
        SbmlOptions { strip_prefixes: true, decode_ids: true }
    }
}

/// A model and the problems found reading it.
#[derive(Debug)]
pub struct SbmlRead {
    pub model: Model,
    pub warnings: Vec<String>,
}

fn sbml_error(e: impl std::fmt::Display) -> Error {
    Error::Sbml(e.to_string())
}

fn attr(e: &BytesStart, name: &str) -> Result<Option<String>, Error> {
    match e.try_get_attribute(name).map_err(sbml_error)? {
        Some(a) => Ok(Some(a.normalized_value(XmlVersion::Implicit1_0).map_err(sbml_error)?.into_owned())),
        None => Ok(None),
    }
}

fn number(value: Option<String>, what: &str) -> Result<Option<f64>, Error> {
    value
        .map(|v| match v.trim() {
            "INF" | "inf" | "Infinity" => Ok(f64::INFINITY),
            "-INF" | "-inf" | "-Infinity" => Ok(f64::NEG_INFINITY),
            t => t.parse::<f64>().map_err(|_| sbml_error(format!("bad {what} {v:?}"))),
        })
        .transpose()
}

/// Decodes `__NN__` (decimal character code) escapes.
fn decode(id: &str) -> String {
    let mut out = String::with_capacity(id.len());
    let mut rest = id;
    while let Some(start) = rest.find("__") {
        let after = &rest[start + 2..];
        let digits = after.bytes().take_while(u8::is_ascii_digit).count();
        let code = (digits > 0 && after[digits..].starts_with("__"))
            .then(|| after[..digits].parse::<u32>().ok().and_then(char::from_u32))
            .flatten();
        match code {
            Some(c) => {
                out.push_str(&rest[..start]);
                out.push(c);
                rest = &after[digits + 2..];
            }
            None => {
                out.push_str(&rest[..start + 2]);
                rest = after;
            }
        }
    }
    out.push_str(rest);
    out
}

/// Splits an identifiers.org URI (or `urn:miriam:ns:id`) into namespace and id.
fn miriam(uri: &str) -> Option<(String, String)> {
    for prefix in ["https://identifiers.org/", "http://identifiers.org/"] {
        if let Some(rest) = uri.strip_prefix(prefix) {
            // identifiers.org/ns/id, or the newer identifiers.org/ns:id
            return rest.split_once('/').or_else(|| rest.split_once(':')).map(|(ns, id)| (ns.to_string(), id.to_string()));
        }
    }
    let rest = uri.strip_prefix("urn:miriam:")?;
    rest.split_once(':').map(|(ns, id)| (ns.to_string(), id.replace("%3A", ":")))
}

#[derive(Default)]
struct RawSpecies {
    metabolite: Metabolite,
    boundary: bool,
}

#[derive(Default)]
struct RawReaction {
    id: String,
    name: String,
    reversible: bool,
    /// `(species id, coefficient)`, boundary species included.
    species: Vec<(String, f64)>,
    lower_param: Option<String>,
    upper_param: Option<String>,
    /// Bounds and objective from kineticLaw parameters (Level 2).
    law_lower: Option<f64>,
    law_upper: Option<f64>,
    law_objective: Option<f64>,
    fbc_gpr: Option<Expr>,
    notes_rule: Option<String>,
    subsystem: String,
    annotation: Annotation,
}

/// The entity whose notes or annotation are being read.
#[derive(Clone, Copy, PartialEq)]
enum Owner {
    None,
    Species,
    Reaction,
    GeneProduct,
}

/// An fbc v3 userDefinedConstraint. Bounds and coefficients may be numbers
/// or parameter ids.
#[derive(Default)]
struct RawConstraint {
    id: String,
    name: String,
    lower: Option<String>,
    upper: Option<String>,
    /// `(variable, coefficient, variableType)`
    components: Vec<(String, String, String)>,
}

#[derive(Default)]
struct Objective {
    id: String,
    maximize: bool,
    terms: Vec<(String, f64)>,
}

pub fn parse(text: &str) -> Result<Model, Error> {
    parse_with(text, &SbmlOptions::default()).map(|r| r.model)
}

pub fn parse_with(text: &str, options: &SbmlOptions) -> Result<SbmlRead, Error> {
    let mut reader = Reader::from_str(text);
    let mut model_id = String::new();
    let mut model_name = String::new();
    let mut compartments = Vec::new();
    let mut species: Vec<RawSpecies> = Vec::new();
    let mut reactions: Vec<RawReaction> = Vec::new();
    let mut genes: Vec<Gene> = Vec::new();
    let mut parameters: HashMap<String, f64> = HashMap::new();
    let mut flux_bounds_v1: Vec<(String, String, f64)> = Vec::new();
    let mut objectives: Vec<Objective> = Vec::new();
    let mut constraints: Vec<RawConstraint> = Vec::new();
    let mut active_objective: Option<String> = None;
    let mut warnings = Vec::new();

    let mut owner = Owner::None;
    let mut in_reaction = false;
    // -1 inside listOfReactants, +1 inside listOfProducts, else 0.
    let mut side = 0.0;
    let mut in_notes = false;
    let mut in_annotation = false;
    let mut line = String::new();
    // open fbc:and / fbc:or nodes of a geneProductAssociation (true = and)
    let mut gpr_stack: Vec<(bool, Vec<Expr>)> = Vec::new();
    let mut in_gpa = false;

    loop {
        let event = reader.read_event().map_err(sbml_error)?;
        match &event {
            Event::Start(e) | Event::Empty(e) => {
                let empty = matches!(event, Event::Empty(_));
                let sbo = attr(e, "sboTerm")?;
                match e.local_name().as_ref() {
                    "model" => {
                        model_id = attr(e, "id")?.unwrap_or_default();
                        model_name = attr(e, "name")?.unwrap_or_default();
                    }
                    "compartment" => compartments
                        .push(Compartment { id: attr(e, "id")?.unwrap_or_default(), name: attr(e, "name")?.unwrap_or_default() }),
                    "species" => {
                        let id = attr(e, "id")?.ok_or_else(|| sbml_error("species without id"))?;
                        let charge = match attr(e, "fbc:charge")?.or(attr(e, "charge")?) {
                            Some(c) => Some(
                                c.trim()
                                    .parse::<f64>()
                                    .map_err(|_| sbml_error(format!("species {id}: bad charge {c:?}")))?
                                    .round() as i32,
                            ),
                            None => None,
                        };
                        let mut s = RawSpecies {
                            metabolite: Metabolite {
                                name: attr(e, "name")?.unwrap_or_default(),
                                compartment: attr(e, "compartment")?.unwrap_or_default(),
                                formula: attr(e, "fbc:chemicalFormula")?.filter(|f| !f.is_empty()),
                                charge,
                                id,
                                ..Default::default()
                            },
                            boundary: attr(e, "boundaryCondition")?.as_deref() == Some("true"),
                        };
                        if let Some(t) = sbo {
                            s.metabolite.annotation.insert("sbo".into(), vec![t]);
                        }
                        species.push(s);
                        owner = if empty { Owner::None } else { Owner::Species };
                    }
                    "parameter" | "localParameter" => {
                        let id = attr(e, "id")?.or(attr(e, "name")?).unwrap_or_default();
                        let value = number(attr(e, "value")?, &id)?;
                        match (in_reaction, reactions.last_mut()) {
                            (true, Some(r)) => match id.as_str() {
                                "LOWER_BOUND" => r.law_lower = value,
                                "UPPER_BOUND" => r.law_upper = value,
                                "OBJECTIVE_COEFFICIENT" => r.law_objective = value,
                                _ => {}
                            },
                            _ => {
                                if let Some(v) = value {
                                    parameters.insert(id, v);
                                }
                            }
                        }
                    }
                    "reaction" => {
                        let mut r = RawReaction {
                            id: attr(e, "id")?.ok_or_else(|| sbml_error("reaction without id"))?,
                            name: attr(e, "name")?.unwrap_or_default(),
                            reversible: attr(e, "reversible")?.as_deref() != Some("false"),
                            lower_param: attr(e, "fbc:lowerFluxBound")?,
                            upper_param: attr(e, "fbc:upperFluxBound")?,
                            ..Default::default()
                        };
                        if let Some(t) = sbo {
                            r.annotation.insert("sbo".into(), vec![t]);
                        }
                        reactions.push(r);
                        in_reaction = !empty;
                        owner = if empty { Owner::None } else { Owner::Reaction };
                    }
                    "listOfReactants" if !empty => side = -1.0,
                    "listOfProducts" if !empty => side = 1.0,
                    "speciesReference" if side != 0.0 && in_reaction => {
                        let r = reactions.last_mut().unwrap();
                        let s = attr(e, "species")?
                            .ok_or_else(|| sbml_error(format!("reaction {}: speciesReference without species", r.id)))?;
                        let coef = number(attr(e, "stoichiometry")?, "stoichiometry")?.unwrap_or(1.0);
                        r.species.push((s, side * coef));
                    }
                    "geneProduct" => {
                        let id = attr(e, "fbc:id")?.or(attr(e, "id")?).unwrap_or_default();
                        let name = attr(e, "fbc:name")?.or(attr(e, "name")?).or(attr(e, "fbc:label")?).unwrap_or_default();
                        let mut g = Gene { id, name, ..Default::default() };
                        if let Some(t) = sbo {
                            g.annotation.insert("sbo".into(), vec![t]);
                        }
                        genes.push(g);
                        owner = if empty { Owner::None } else { Owner::GeneProduct };
                    }
                    "geneProductAssociation" if in_reaction && !empty => {
                        in_gpa = true;
                        gpr_stack = vec![(false, Vec::new())];
                    }
                    name @ ("and" | "or") if in_gpa && !empty => gpr_stack.push((name == "and", Vec::new())),
                    "geneProductRef" if in_gpa => {
                        let g = attr(e, "fbc:geneProduct")?.or(attr(e, "geneProduct")?).unwrap_or_default();
                        gpr_stack.last_mut().unwrap().1.push(Expr::Gene(g));
                    }
                    "userDefinedConstraint" => constraints.push(RawConstraint {
                        id: attr(e, "fbc:id")?.or(attr(e, "id")?).unwrap_or_default(),
                        name: attr(e, "fbc:name")?.or(attr(e, "name")?).unwrap_or_default(),
                        lower: attr(e, "fbc:lowerBound")?.or(attr(e, "lowerBound")?),
                        upper: attr(e, "fbc:upperBound")?.or(attr(e, "upperBound")?),
                        components: Vec::new(),
                    }),
                    "userDefinedConstraintComponent" => {
                        if let Some(c) = constraints.last_mut() {
                            c.components.push((
                                attr(e, "fbc:variable")?.or(attr(e, "variable")?).unwrap_or_default(),
                                attr(e, "fbc:coefficient")?.or(attr(e, "coefficient")?).unwrap_or_else(|| "1".into()),
                                attr(e, "fbc:variableType")?.or(attr(e, "variableType")?).unwrap_or_else(|| "linear".into()),
                            ));
                        }
                    }
                    "fluxBound" => flux_bounds_v1.push((
                        attr(e, "fbc:reaction")?.or(attr(e, "reaction")?).unwrap_or_default(),
                        attr(e, "fbc:operation")?.or(attr(e, "operation")?).unwrap_or_default(),
                        number(attr(e, "fbc:value")?.or(attr(e, "value")?), "flux bound")?.unwrap_or(0.0),
                    )),
                    "listOfObjectives" => active_objective = attr(e, "fbc:activeObjective")?.or(attr(e, "activeObjective")?),
                    "objective" => objectives.push(Objective {
                        id: attr(e, "fbc:id")?.or(attr(e, "id")?).unwrap_or_default(),
                        maximize: attr(e, "fbc:type")?.or(attr(e, "type")?).as_deref() != Some("minimize"),
                        terms: Vec::new(),
                    }),
                    "fluxObjective" => {
                        if let Some(o) = objectives.last_mut() {
                            o.terms.push((
                                attr(e, "fbc:reaction")?.or(attr(e, "reaction")?).unwrap_or_default(),
                                number(attr(e, "fbc:coefficient")?.or(attr(e, "coefficient")?), "coefficient")?.unwrap_or(1.0),
                            ));
                        }
                    }
                    "notes" if !empty => in_notes = true,
                    "annotation" if !empty => in_annotation = true,
                    "li" if in_annotation => {
                        if let Some((ns, id)) = attr(e, "rdf:resource")?.as_deref().and_then(miriam) {
                            let target = match owner {
                                Owner::Species => species.last_mut().map(|s| &mut s.metabolite.annotation),
                                Owner::Reaction => reactions.last_mut().map(|r| &mut r.annotation),
                                Owner::GeneProduct => genes.last_mut().map(|g| &mut g.annotation),
                                Owner::None => None,
                            };
                            if let Some(a) = target {
                                a.entry(ns).or_default().push(id);
                            }
                        }
                    }
                    _ => {}
                }
            }
            Event::Text(t) if in_notes => line.push_str(&t.xml_content(XmlVersion::Implicit1_0)),
            Event::GeneralRef(r) if in_notes => {
                if let Some(c) = r.resolve_char_ref().map_err(sbml_error)? {
                    line.push(c);
                } else {
                    line.push_str(match r.as_ref() {
                        "amp" => "&",
                        "lt" => "<",
                        "gt" => ">",
                        "quot" => "\"",
                        "apos" => "'",
                        _ => "",
                    });
                }
            }
            Event::End(e) => match e.local_name().as_ref() {
                "reaction" => {
                    in_reaction = false;
                    owner = Owner::None;
                }
                "species" | "geneProduct" => owner = Owner::None,
                "listOfReactants" | "listOfProducts" => side = 0.0,
                "annotation" => in_annotation = false,
                name @ ("and" | "or") if in_gpa => {
                    let (and, terms) = gpr_stack.pop().unwrap();
                    let node = match terms.len() {
                        1 => terms.into_iter().next().unwrap(),
                        _ if and => Expr::And(terms),
                        _ => Expr::Or(terms),
                    };
                    let _ = name;
                    gpr_stack.last_mut().unwrap().1.push(node);
                }
                "geneProductAssociation" if in_gpa => {
                    in_gpa = false;
                    let (_, mut top) = gpr_stack.pop().unwrap();
                    if let Some(r) = reactions.last_mut() {
                        r.fbc_gpr = top.pop();
                    }
                }
                name if in_notes => {
                    note_line(&line, owner, &mut species, &mut reactions, &mut warnings);
                    line.clear();
                    if name == "notes" {
                        in_notes = false;
                    }
                }
                _ => {}
            },
            Event::Eof => break,
            _ => {}
        }
    }
    if reactions.is_empty() {
        return Err(sbml_error("no reactions found"));
    }

    // ---- assemble ----------------------------------------------------------
    let clean = |id: &str, prefix: &str| -> String {
        let id = if options.strip_prefixes { id.strip_prefix(prefix).unwrap_or(id) } else { id };
        if options.decode_ids { decode(id) } else { id.to_string() }
    };
    let mut model = Model::new(clean(&model_id, ""));
    model.name = model_name;
    model.compartments = compartments;

    let boundary: HashSet<&str> = species.iter().filter(|s| s.boundary).map(|s| s.metabolite.id.as_str()).collect();
    let met_ids =
        clean_ids(species.iter().filter(|s| !s.boundary).map(|s| s.metabolite.id.as_str()), "M_", &clean, &mut warnings);
    let gene_ids = clean_ids(genes.iter().map(|g| g.id.as_str()), "G_", &clean, &mut warnings);
    let rxn_ids = clean_ids(reactions.iter().map(|r| r.id.as_str()), "R_", &clean, &mut warnings);
    for s in &species {
        if !s.boundary {
            let mut m = s.metabolite.clone();
            m.id = met_ids[m.id.as_str()].clone();
            model.add_metabolite(m)?;
        }
    }
    for g in &genes {
        let mut g = g.clone();
        g.id = gene_ids[g.id.as_str()].clone();
        model.add_gene(g)?;
    }

    let objective = active_objective.as_ref().and_then(|id| objectives.iter().find(|o| &o.id == id)).or(objectives.first());
    let mut v1_bounds: HashMap<&str, (Option<f64>, Option<f64>)> = HashMap::new();
    for (r, op, v) in &flux_bounds_v1 {
        let b = v1_bounds.entry(r.as_str()).or_default();
        match op.as_str() {
            "greaterEqual" | "greater" => b.0 = Some(*v),
            "lessEqual" | "less" => b.1 = Some(*v),
            "equal" => *b = (Some(*v), Some(*v)),
            op => warnings.push(format!("reaction {r}: unknown flux bound operation {op:?}")),
        }
    }
    let param = |p: &Option<String>, r: &str, warnings: &mut Vec<String>| -> Option<f64> {
        let p = p.as_ref()?;
        let v = parameters.get(p).copied();
        if v.is_none() {
            warnings.push(format!("reaction {r}: flux bound parameter {p:?} not found"));
        }
        v
    };

    for r in &reactions {
        let mut metabolites = Vec::with_capacity(r.species.len());
        for (s, c) in &r.species {
            if boundary.contains(s.as_str()) {
                continue;
            }
            let i = met_ids
                .get(s.as_str())
                .and_then(|id| model.metabolite_index(id))
                .ok_or_else(|| sbml_error(format!("reaction {}: unknown species {s}", r.id)))?;
            metabolites.push((i, *c));
        }
        let v1 = v1_bounds.get(r.id.as_str()).copied().unwrap_or_default();
        let lower = param(&r.lower_param, &r.id, &mut warnings).or(v1.0).or(r.law_lower);
        let upper = param(&r.upper_param, &r.id, &mut warnings).or(v1.1).or(r.law_upper);
        let objective_coefficient = match objective {
            Some(o) => o.terms.iter().filter(|(id, _)| *id == r.id).map(|t| t.1).sum(),
            None => r.law_objective.unwrap_or(0.0),
        };
        let id = rxn_ids[r.id.as_str()].clone();
        let j = model.add_reaction(Reaction {
            name: r.name.clone(),
            metabolites,
            lower_bound: lower.unwrap_or(if r.reversible { -1000.0 } else { 0.0 }),
            upper_bound: upper.unwrap_or(1000.0),
            objective_coefficient,
            gpr: None,
            subsystem: r.subsystem.clone(),
            annotation: r.annotation.clone(),
            id,
        })?;
        if let Some(e) = &r.fbc_gpr {
            let mut missing = Vec::new();
            let gpr = e.resolve(&mut |g: &str| match gene_ids.get(g) {
                Some(id) => model.gene_index(id).unwrap(),
                None => {
                    missing.push(g.to_string());
                    model.gene_or_insert(&clean(g, "G_"))
                }
            });
            if !missing.is_empty() {
                warnings.push(format!("reaction {}: gene products {missing:?} not declared", r.id));
            }
            model.reactions[j].gpr = Some(gpr);
        } else if let Some(rule) = &r.notes_rule
            && let Err(e) = model.set_gene_rule(j, rule)
        {
            warnings.push(e.to_string());
        }
    }
    for c in &constraints {
        if let Some(k) = constraint(c, &parameters, &rxn_ids, &model, &mut warnings) {
            model.add_constraint(k)?;
        }
    }
    if let Some(o) = objective {
        model.maximize = o.maximize;
        for (id, _) in &o.terms {
            if !rxn_ids.contains_key(id.as_str()) {
                warnings.push(format!("objective reaction {id} not in model"));
            }
        }
    }
    Ok(SbmlRead { model, warnings })
}

/// Converts an fbc v3 constraint, or warns why it can't be used.
fn constraint(
    c: &RawConstraint,
    parameters: &HashMap<String, f64>,
    rxn_ids: &HashMap<&str, String>,
    model: &Model,
    warnings: &mut Vec<String>,
) -> Option<Constraint> {
    let value = |v: &str| v.trim().parse::<f64>().ok().or_else(|| parameters.get(v).copied());
    let bound = |b: &Option<String>, default: f64, warnings: &mut Vec<String>| match b {
        None => Some(default),
        Some(b) => {
            let v = value(b);
            if v.is_none() {
                warnings.push(format!("constraint {}: bound {b:?} not found", c.id));
            }
            v
        }
    };
    let lower_bound = bound(&c.lower, f64::NEG_INFINITY, warnings)?;
    let upper_bound = bound(&c.upper, f64::INFINITY, warnings)?;
    let mut reactions = Vec::with_capacity(c.components.len());
    for (var, coef, kind) in &c.components {
        if kind != "linear" {
            warnings.push(format!("constraint {} skipped: {kind} terms are not supported", c.id));
            return None;
        }
        let Some(j) = rxn_ids.get(var.as_str()).and_then(|id| model.reaction_index(id)) else {
            warnings.push(format!("constraint {} skipped: variable {var} is not a reaction", c.id));
            return None;
        };
        let Some(a) = value(coef) else {
            warnings.push(format!("constraint {} skipped: coefficient {coef:?} not found", c.id));
            return None;
        };
        reactions.push((j, a));
    }
    Some(Constraint { id: c.id.clone(), name: c.name.clone(), reactions, lower_bound, upper_bound })
}

/// Cleaned ids by original id. Where cleaning would make two ids equal
/// (`M_ADP` and `ADP`), those keep their original ids.
fn clean_ids<'a>(
    ids: impl Iterator<Item = &'a str>,
    prefix: &str,
    clean: &impl Fn(&str, &str) -> String,
    warnings: &mut Vec<String>,
) -> HashMap<&'a str, String> {
    let ids: Vec<&str> = ids.collect();
    let mut count: HashMap<String, usize> = HashMap::new();
    for id in &ids {
        *count.entry(clean(id, prefix)).or_default() += 1;
    }
    ids.into_iter()
        .map(|id| {
            let c = clean(id, prefix);
            if count[&c] > 1 && c != id {
                warnings.push(format!("id {id} kept as is: cleaning it gives {c}, which is taken"));
                (id, id.to_string())
            } else {
                (id, c)
            }
        })
        .collect()
}

/// Handles one paragraph of notes text.
fn note_line(line: &str, owner: Owner, species: &mut [RawSpecies], reactions: &mut [RawReaction], warnings: &mut Vec<String>) {
    let Some((key, value)) = line.trim().split_once(':') else {
        return;
    };
    let key = key.trim().to_ascii_uppercase().replace(' ', "_");
    let value = value.trim();
    match (owner, key.as_str()) {
        (Owner::Reaction, "GENE_ASSOCIATION" | "GPR_ASSOCIATION") => {
            if let Some(r) = reactions.last_mut() {
                r.notes_rule = Some(value.to_string());
            }
        }
        (Owner::Reaction, "SUBSYSTEM") => {
            if let Some(r) = reactions.last_mut() {
                r.subsystem = value.to_string();
            }
        }
        (Owner::Species, "FORMULA") => {
            if let Some(s) = species.last_mut()
                && s.metabolite.formula.is_none()
                && !value.is_empty()
            {
                s.metabolite.formula = Some(value.to_string());
            }
        }
        (Owner::Species, "CHARGE") => {
            if let Some(s) = species.last_mut()
                && s.metabolite.charge.is_none()
                && !value.is_empty()
            {
                match value.parse::<f64>() {
                    Ok(c) => s.metabolite.charge = Some(c.round() as i32),
                    Err(_) => warnings.push(format!("species {}: bad charge {value:?}", s.metabolite.id)),
                }
            }
        }
        _ => {}
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn id_decoding() {
        assert_eq!(decode("glc__D_e"), "glc__D_e");
        assert_eq!(decode("EX_glc__40__e__41__"), "EX_glc(e)");
        assert_eq!(decode("a__x__b"), "a__x__b");
        assert_eq!(miriam("https://identifiers.org/kegg.compound/C00031"), Some(("kegg.compound".into(), "C00031".into())));
        assert_eq!(miriam("http://identifiers.org/CHEBI:4167"), Some(("CHEBI".into(), "4167".into())));
        assert_eq!(miriam("urn:miriam:obo.chebi:CHEBI%3A4167"), Some(("obo.chebi".into(), "CHEBI:4167".into())));
    }
}
