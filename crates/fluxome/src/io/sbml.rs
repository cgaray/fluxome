//! SBML for constraint-based models: a reader, and a writer ([`to_string`])
//! of Level 3 fbc files as cobrapy writes them. The reader takes:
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
//! are linear in reaction fluxes; others are skipped with a warning. Groups
//! (the `groups` package) of kind `partonomy` give their member reactions'
//! subsystems, ahead of notes.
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
//! [`SbmlOptions`]); compartment and constraint ids are decoded too. The
//! writer adds the prefixes and escapes, so ids round-trip.

use std::collections::{HashMap, HashSet};

use quick_xml::events::{BytesDecl, BytesEnd, BytesStart, BytesText, Event};
use quick_xml::{Reader, Writer, XmlVersion};

use super::clean_ids;
use crate::gpr::{Expr, Gpr};
use crate::{Annotation, Compartment, Constraint, Error, Gene, Metabolite, Model, Note, Notes, Reaction};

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

fn boolean(e: &BytesStart, name: &str, default: bool) -> Result<bool, Error> {
    match attr(e, name)?.as_deref().map(str::trim) {
        None => Ok(default),
        Some("true" | "1") => Ok(true),
        Some("false" | "0") => Ok(false),
        Some(v) => Err(sbml_error(format!("bad {name} boolean {v:?}"))),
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
            return rest.split_once(['/', ':']).map(|(ns, id)| (ns.to_string(), id.to_string()));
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
    notes: Notes,
}

/// The entity whose notes or annotation are being read.
#[derive(Clone, Copy, PartialEq)]
enum Owner {
    None,
    Model,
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

/// A groups-package group; partonomies name reactions' subsystems.
struct Group {
    id: String,
    name: String,
    kind: String,
    members: Vec<String>,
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
    let mut model = Model::default();
    let mut model_about = None;
    let mut model_rdf = false;
    let mut model_subject = false;
    let mut compartments = Vec::new();
    let mut species: Vec<RawSpecies> = Vec::new();
    let mut reactions: Vec<RawReaction> = Vec::new();
    let mut genes: Vec<Gene> = Vec::new();
    let mut parameters: HashMap<String, f64> = HashMap::new();
    let mut flux_bounds_v1: Vec<(String, String, f64)> = Vec::new();
    let mut objectives: Vec<Objective> = Vec::new();
    let mut constraints: Vec<RawConstraint> = Vec::new();
    let mut groups: Vec<Group> = Vec::new();
    let mut active_objective: Option<String> = None;
    let mut warnings = Vec::new();

    let mut owner = Owner::None;
    let mut in_reaction = false;
    // -1 inside listOfReactants, +1 inside listOfProducts, else 0.
    let mut side = 0.0;
    let mut in_notes = false;
    let mut annotation_depth = None;
    let mut line = String::new();
    // open fbc:and / fbc:or nodes of a geneProductAssociation (true = and)
    let mut gpr_stack: Vec<(bool, Vec<Expr>)> = Vec::new();
    let mut in_gpa = false;

    // quick-xml checks matching end tags but allows EOF inside an open element.
    let mut depth = 0usize;
    let mut root_seen = false;
    let mut omitted_math = false;
    let mut omitted_metadata = false;
    loop {
        let event = reader.read_event().map_err(sbml_error)?;
        if depth == 0 {
            match &event {
                Event::Start(e) | Event::Empty(e) => {
                    if root_seen || e.local_name().as_ref() != "sbml" {
                        return Err(sbml_error("expected a single sbml root element"));
                    }
                    root_seen = true;
                }
                Event::Text(t) if !t.as_ref().trim_ascii().is_empty() => return Err(sbml_error("text outside sbml root")),
                Event::CData(_) | Event::GeneralRef(_) => return Err(sbml_error("content outside sbml root")),
                _ => {}
            }
        }
        match event {
            Event::Start(_) if depth >= 256 => return Err(sbml_error("XML nested more than 256 levels")),
            Event::Start(_) => depth += 1,
            Event::End(_) => depth -= 1,
            Event::Eof if depth != 0 => return Err(sbml_error("unexpected end of XML inside an element")),
            Event::Eof => break,
            _ => {}
        }
        match &event {
            Event::Start(e) | Event::Empty(e) => {
                let empty = matches!(event, Event::Empty(_));
                // Markup inside metadata cannot declare model objects.
                if in_notes {
                    continue;
                }
                if let Some(level) = annotation_depth {
                    match e.local_name().as_ref() {
                        // Ignore private RDF copies in application extensions and references
                        // describing another subject in the same annotation.
                        name if owner == Owner::Model && depth == level + 1 && !empty => {
                            model_rdf = name == "RDF";
                            omitted_metadata |= !model_rdf;
                        }
                        name if owner == Owner::Model && depth == level + 2 && !empty => {
                            let about = attr(e, "rdf:about")?;
                            model_subject = model_rdf && name == "Description" && about == model_about;
                            omitted_metadata |= !model_subject;
                        }
                        "li" if owner != Owner::Model || model_subject => {
                            if let Some((ns, id)) = attr(e, "rdf:resource")?.as_deref().and_then(miriam) {
                                let target = match owner {
                                    Owner::Species => species.last_mut().map(|s| &mut s.metabolite.annotation),
                                    Owner::Reaction => reactions.last_mut().map(|r| &mut r.annotation),
                                    Owner::GeneProduct => genes.last_mut().map(|g| &mut g.annotation),
                                    Owner::Model => Some(&mut model.annotation),
                                    Owner::None => None,
                                };
                                if let Some(a) = target {
                                    let ids = a.entry(ns).or_default();
                                    // Several model qualifiers can identify the same resource.
                                    if owner != Owner::Model || !ids.contains(&id) {
                                        ids.push(id);
                                    }
                                }
                            } else if owner == Owner::Model {
                                omitted_metadata = true;
                            }
                        }
                        name if owner == Owner::Model => {
                            // The flat COBRA map cannot encode provenance or RDF qualifiers.
                            omitted_metadata |= !matches!(name, "RDF" | "Description" | "Bag" | "is");
                        }
                        _ => {}
                    }
                    continue;
                }
                // In a standard SBML document, direct children of model are at depth 3.
                if !empty && depth == 3 && matches!(e.local_name().as_ref(), "notes" | "annotation") {
                    owner = Owner::Model;
                }
                let sbo = attr(e, "sboTerm")?;
                match e.local_name().as_ref() {
                    "submodel" | "modelDefinition" | "externalModelDefinition" => {
                        return Err(sbml_error("SBML submodels are unsupported. Flatten the document before importing it."));
                    }
                    "math" => omitted_math = true,
                    "model" => {
                        model.id = attr(e, "id")?.unwrap_or_default();
                        model.name = attr(e, "name")?.unwrap_or_default();
                        model_about = attr(e, "metaid")?.map(|id| format!("#{id}"));
                        if let Some(t) = sbo {
                            model.annotation.insert("sbo".into(), vec![t]);
                        }
                    }
                    "compartment" => compartments
                        .push(Compartment { id: attr(e, "id")?.unwrap_or_default(), name: attr(e, "name")?.unwrap_or_default() }),
                    "species" => {
                        let id = attr(e, "id")?.ok_or_else(|| sbml_error("species without id"))?;
                        let charge = attr(e, "fbc:charge")?.or(attr(e, "charge")?).map(|c| parse_charge(&id, &c)).transpose()?;
                        let mut s = RawSpecies {
                            metabolite: Metabolite {
                                name: attr(e, "name")?.unwrap_or_default(),
                                compartment: attr(e, "compartment")?.unwrap_or_default(),
                                formula: attr(e, "fbc:chemicalFormula")?.filter(|f| !f.is_empty()),
                                charge,
                                id,
                                ..Default::default()
                            },
                            boundary: boolean(e, "boundaryCondition", false)?,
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
                            reversible: boolean(e, "reversible", true)?,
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
                        // the label is often just the id (cobrapy writes it so); it is
                        // the name only when it differs
                        let plain = decode(id.strip_prefix("G_").unwrap_or(&id));
                        let label = attr(e, "fbc:label")?.filter(|l| *l != id && *l != plain);
                        let name = attr(e, "fbc:name")?.or(attr(e, "name")?).or(label).unwrap_or_default();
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
                    "group" => groups.push(Group {
                        id: attr(e, "groups:id")?.or(attr(e, "id")?).unwrap_or_default(),
                        name: attr(e, "groups:name")?.or(attr(e, "name")?).unwrap_or_default(),
                        kind: attr(e, "groups:kind")?.or(attr(e, "kind")?).unwrap_or_default(),
                        members: Vec::new(),
                    }),
                    "member" => {
                        if let (Some(g), Some(r)) = (groups.last_mut(), attr(e, "groups:idRef")?.or(attr(e, "idRef")?)) {
                            g.members.push(r);
                        }
                    }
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
                    "annotation" if !empty => annotation_depth = Some(depth),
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
                _ if annotation_depth.is_some() => {
                    if annotation_depth == Some(depth + 1) {
                        annotation_depth = None;
                        if owner == Owner::Model {
                            owner = Owner::None;
                        }
                    } else if annotation_depth == Some(depth) {
                        model_rdf = false;
                    } else if annotation_depth == depth.checked_sub(1) {
                        model_subject = false;
                    }
                }
                name if in_notes => {
                    if owner == Owner::Model {
                        if let Some((key, value)) = line.trim().split_once(':')
                            && !key.trim().is_empty()
                            && name == "p"
                        {
                            omitted_metadata |= model.notes.insert(key.trim().into(), parse_note(value.trim())).is_some();
                        } else if !line.trim().is_empty() {
                            omitted_metadata = true;
                        }
                        if name == "notes" {
                            owner = Owner::None;
                        }
                    } else {
                        note_line(&line, owner, &mut species, &mut reactions, &mut genes)?;
                    }
                    line.clear();
                    if name == "notes" {
                        in_notes = false;
                    }
                }

                "reaction" => {
                    in_reaction = false;
                    owner = Owner::None;
                }
                "species" | "geneProduct" => owner = Owner::None,
                "listOfReactants" | "listOfProducts" => side = 0.0,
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
                _ => {}
            },
            _ => {}
        }
    }
    if reactions.is_empty() {
        return Err(sbml_error("no reactions found"));
    }

    if omitted_math {
        warnings.push("SBML contains equations that Fluxome ignores. Conversion will discard them.".into());
    }
    if omitted_metadata {
        warnings.push("SBML model-level metadata may lose formatting, history and relationship qualifiers.".into());
    }

    // ---- assemble ----------------------------------------------------------
    let clean = |id: &str, prefix: &str| -> String {
        let id = if options.strip_prefixes { id.strip_prefix(prefix).unwrap_or(id) } else { id };
        if options.decode_ids { decode(id) } else { id.to_string() }
    };
    model.id = clean(&model.id, "");
    let compartment_ids = clean_ids(
        compartments.iter().map(|c| c.id.as_str()).chain(species.iter().map(|s| s.metabolite.compartment.as_str())),
        |id| clean(id, ""),
        &mut warnings,
    );
    model.compartments =
        compartments.iter().map(|c| Compartment { id: compartment_ids[c.id.as_str()].clone(), name: c.name.clone() }).collect();

    let boundary: HashSet<&str> = species.iter().filter(|s| s.boundary).map(|s| s.metabolite.id.as_str()).collect();
    let met_ids =
        clean_ids(species.iter().filter(|s| !s.boundary).map(|s| s.metabolite.id.as_str()), |id| clean(id, "M_"), &mut warnings);
    let gene_ids = clean_ids(genes.iter().map(|g| g.id.as_str()), |id| clean(id, "G_"), &mut warnings);
    let rxn_ids = clean_ids(reactions.iter().map(|r| r.id.as_str()), |id| clean(id, "R_"), &mut warnings);
    let constraint_ids = clean_ids(constraints.iter().map(|c| c.id.as_str()), |id| clean(id, ""), &mut warnings);
    for s in &species {
        if !s.boundary {
            let mut m = s.metabolite.clone();
            m.id = met_ids[m.id.as_str()].clone();
            m.compartment = compartment_ids[m.compartment.as_str()].clone();
            model.add_metabolite(m)?;
        }
    }
    for g in &genes {
        let mut g = g.clone();
        g.id = gene_ids[g.id.as_str()].clone();
        model.add_gene(g)?;
    }

    // a reaction's subsystem is its first partonomy group, else from notes
    let mut subsystems: HashMap<&str, &str> = HashMap::new();
    for g in groups.iter().filter(|g| g.kind == "partonomy") {
        let name = if g.name.is_empty() { &g.id } else { &g.name };
        for m in &g.members {
            subsystems.entry(m.as_str()).or_insert(name.as_str());
        }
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
            Some(_) => -0.0, // Accumulate in document order once the reaction index is complete.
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
            subsystem: subsystems.get(r.id.as_str()).map_or_else(|| r.subsystem.clone(), |s| s.to_string()),
            annotation: r.annotation.clone(),
            notes: r.notes.clone(),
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
        if let Some(mut k) = constraint(c, &parameters, &rxn_ids, &model, &mut warnings) {
            k.id = constraint_ids[c.id.as_str()].clone();
            model.add_constraint(k)?;
        }
    }
    if let Some(o) = objective {
        model.maximize = o.maximize;
        for (id, coefficient) in &o.terms {
            if let Some(j) = rxn_ids.get(id.as_str()).and_then(|clean| model.reaction_index(clean)) {
                model.reactions[j].objective_coefficient += coefficient;
            } else {
                warnings.push(format!("objective reaction {id} not in model"));
            }
        }
    }
    model.validate()?;
    Ok(SbmlRead { model, warnings })
}

/// Converts an fbc v3 constraint, or warns why it can't be used.
fn constraint(
    c: &RawConstraint,
    parameters: &HashMap<String, f64>,
    rxn_ids: &indexmap::IndexMap<&str, String>,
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

fn parse_charge(id: &str, text: &str) -> Result<i32, Error> {
    let value = text.trim().parse().map_err(|_| sbml_error(format!("species {id}: bad charge {text:?}")))?;
    super::charge(id, value)
}

/// Handles one paragraph of notes text.
fn note_line(
    line: &str,
    owner: Owner,
    species: &mut [RawSpecies],
    reactions: &mut [RawReaction],
    genes: &mut [Gene],
) -> Result<(), Error> {
    let Some((name, value)) = line.trim().split_once(':') else {
        return Ok(());
    };
    let key = name.trim().to_ascii_uppercase().replace(' ', "_");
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
                s.metabolite.charge = Some(parse_charge(&s.metabolite.id, value)?);
            }
        }
        // the keys above are model fields; anything else is a note
        (Owner::Species | Owner::Reaction | Owner::GeneProduct, _) if !name.trim().is_empty() => {
            let notes = match owner {
                Owner::Species => species.last_mut().map(|s| &mut s.metabolite.notes),
                Owner::Reaction => reactions.last_mut().map(|r| &mut r.notes),
                _ => genes.last_mut().map(|g| &mut g.notes),
            };
            if let Some(notes) = notes {
                notes.insert(name.trim().to_string(), parse_note(value));
            }
        }
        _ => {}
    }
    Ok(())
}

/// A note's value: a list written as `["a", "b"]` (as fluxome writes one) or
/// `['a', 'b']` (as cobrapy does), else text.
fn parse_note(value: &str) -> Note {
    if let Ok(list) = serde_json::from_str::<Vec<String>>(value) {
        return Note::List(list);
    }
    let quoted = |s: &str| {
        let s = s.trim();
        (s.len() >= 2 && s.starts_with('\'') && s.ends_with('\'')).then(|| s[1..s.len() - 1].to_string())
    };
    if let Some(inner) = value.strip_prefix('[').and_then(|v| v.strip_suffix(']')) {
        if inner.trim().is_empty() {
            return Note::List(Vec::new());
        }
        if let Some(list) = inner.split(',').map(quoted).collect::<Option<Vec<_>>>() {
            return Note::List(list);
        }
    }
    Note::Text(value.to_string())
}

/// A note's value as SBML notes text, which [`parse_note`] reads back.
fn note_text(note: &Note) -> String {
    match note {
        Note::Text(s) => s.clone(),
        Note::List(xs) => serde_json::to_string(xs).expect("strings serialize"),
    }
}

// ---- writing ---------------------------------------------------------------

const CORE_NS: &str = "http://www.sbml.org/sbml/level3/version1/core";
const FBC_V2_NS: &str = "http://www.sbml.org/sbml/level3/version1/fbc/version2";
const FBC_V3_NS: &str = "http://www.sbml.org/sbml/level3/version1/fbc/version3";
const GROUPS_NS: &str = "http://www.sbml.org/sbml/level3/version1/groups/version1";
const UNITS: &str = "mmol_per_gDW_per_hr";

/// Escapes `id` into an SBML SId (`[A-Za-z_][A-Za-z0-9_]*`) after `prefix`:
/// other characters become `__NN__` (decimal character code), which
/// [`decode`] undoes. Underscores are escaped too where they would make the
/// decoding ambiguous (`a_(` or a literal `__40__`).
fn sid(prefix: &str, id: &str) -> String {
    let escape = |all_underscores: bool| {
        let mut out = String::from(prefix);
        for c in id.chars() {
            // a digit can't start an id
            let keep = c.is_ascii_alphabetic() || (c.is_ascii_digit() && !out.is_empty()) || (c == '_' && !all_underscores);
            if keep {
                out.push(c);
            } else {
                out.push_str(&format!("__{}__", c as u32));
            }
        }
        out
    };
    let out = escape(false);
    if decode(&out[prefix.len()..]) == id { out } else { escape(true) }
}

/// A number as SBML writes it: `INF`/`-INF` for infinities, else the
/// shortest form that reads back exactly.
fn num(x: f64) -> String {
    if x == f64::INFINITY {
        "INF".into()
    } else if x == f64::NEG_INFINITY {
        "-INF".into()
    } else {
        let s = x.to_string();
        if s.len() > 24 { format!("{x:e}") } else { s }
    }
}

/// An indented XML writer. Attributes with empty values are left out.
struct Xml(Writer<Vec<u8>>);

impl Xml {
    fn event(&mut self, event: Event<'_>) {
        self.0.write_event(event).expect("writing to a Vec cannot fail");
    }

    fn start(&mut self, name: &str, attrs: &[(&str, &str)]) {
        self.open(name, attrs, true);
    }

    fn empty(&mut self, name: &str, attrs: &[(&str, &str)]) {
        self.open(name, attrs, false);
    }

    fn open(&mut self, name: &str, attrs: &[(&str, &str)], children: bool) {
        let tag = BytesStart::new(name).with_attributes(attrs.iter().copied().filter(|(_, v)| !v.is_empty()));
        self.event(if children { Event::Start(tag) } else { Event::Empty(tag) });
    }

    fn end(&mut self, name: &str) {
        self.event(Event::End(BytesEnd::new(name)));
    }

    /// Notes as XHTML paragraphs `key: value`, as cobrapy writes them.
    fn notes(&mut self, notes: &Notes) {
        if notes.is_empty() {
            return;
        }
        self.start("notes", &[]);
        self.start("html", &[("xmlns", "http://www.w3.org/1999/xhtml")]);
        for (key, note) in notes {
            self.start("p", &[]);
            let text = format!("{key}: {}", note_text(note));
            self.event(Event::Text(BytesText::from_escaped(quick_xml::escape::partial_escape(text))));
            self.end("p");
        }
        self.end("html");
        self.end("notes");
    }

    /// MIRIAM cross-references as `bqbiol:is` identifiers.org URIs.
    fn annotation(&mut self, metaid: &str, refs: &[(&str, &str)]) {
        self.start("annotation", &[]);
        self.start(
            "rdf:RDF",
            &[
                ("xmlns:rdf", "http://www.w3.org/1999/02/22-rdf-syntax-ns#"),
                ("xmlns:bqbiol", "http://biomodels.net/biology-qualifiers/"),
            ],
        );
        self.start("rdf:Description", &[("rdf:about", &format!("#{metaid}"))]);
        self.start("bqbiol:is", &[]);
        self.start("rdf:Bag", &[]);
        for (ns, id) in refs {
            self.empty("rdf:li", &[("rdf:resource", &format!("https://identifiers.org/{ns}/{id}"))]);
        }
        for name in ["rdf:Bag", "bqbiol:is", "rdf:Description", "rdf:RDF", "annotation"] {
            self.end(name);
        }
    }
}

/// The `sboTerm` attribute and the remaining cross-references of an
/// annotation. A single valid `"sbo"` entry becomes the attribute; others
/// are written as identifiers.org `sbo` URIs, which read back the same.
fn split_annotation(a: &Annotation) -> (&str, Vec<(&str, &str)>) {
    let valid = |t: &str| t.len() == 11 && t.starts_with("SBO:") && t[4..].bytes().all(|b| b.is_ascii_digit());
    let sbo = match a.get("sbo").map(Vec::as_slice) {
        Some([t]) if valid(t) => t.as_str(),
        _ => "",
    };
    let refs = a
        .iter()
        .filter(|(k, _)| sbo.is_empty() || k.as_str() != "sbo")
        .flat_map(|(k, vs)| vs.iter().map(move |v| (k.as_str(), v.as_str())))
        .collect();
    (sbo, refs)
}

/// Global parameters for flux bounds and constraint terms. Common bounds
/// share a parameter, as in cobrapy; others get their own.
struct Params {
    /// `(id, value, sboTerm)`
    list: Vec<(String, f64, &'static str)>,
    /// `(value, id)` of the shared ones
    shared: Vec<(f64, String)>,
    /// every SId in the file
    used: HashSet<String>,
}

impl Params {
    /// Unprefixed IDs share the SBML namespace with generated M_, R_ and G_
    /// IDs. Escape the original instead of adding a suffix that changes it.
    fn unprefixed(&mut self, original: &str) -> Result<String, Error> {
        let mut id = sid("", original);
        if !self.used.insert(id.clone()) {
            id = original.chars().map(|c| format!("__{}__", c as u32)).collect();
            if !self.used.insert(id.clone()) {
                return Err(sbml_error(format!("cannot encode {original:?} as a unique SBML id")));
            }
        }
        Ok(id)
    }

    /// `base`, or `base_2`, `base_3`, ... if taken.
    fn fresh(&mut self, base: String) -> String {
        let mut id = base.clone();
        let mut n = 1;
        while self.used.contains(&id) {
            n += 1;
            id = format!("{base}_{n}");
        }
        self.used.insert(id.clone());
        id
    }

    fn add(&mut self, base: &str, value: f64, sbo: &'static str) -> String {
        let id = self.fresh(base.into());
        self.list.push((id.clone(), value, sbo));
        id
    }

    /// A shared parameter (default flux bound) for `value`.
    fn add_shared(&mut self, base: &str, value: f64) -> String {
        let id = self.add(base, value, "SBO:0000626");
        self.shared.push((value, id.clone()));
        id
    }

    /// A bound: the shared parameter for `value` if there is one (infinite
    /// values get one), else a new parameter.
    fn bound(&mut self, value: f64, base: &str) -> String {
        if let Some((_, id)) = self.shared.iter().find(|(v, _)| *v == value) {
            return id.clone();
        }
        match value {
            f64::INFINITY => self.add_shared("cobra_plus_inf", value),
            f64::NEG_INFINITY => self.add_shared("cobra_minus_inf", value),
            _ => self.add(base, value, "SBO:0000625"),
        }
    }
}

/// Writes a model as SBML Level 3 Version 1 with fbc version 2, as cobrapy
/// and BiGG do (fbc version 3 if the model has [`crate::Constraint`]s,
/// which are written as user-defined constraints).
///
/// Ids get the `M_`, `R_` and `G_` prefixes and `__NN__` escapes (see
/// [`SbmlOptions`]), so they read back unchanged. Subsystems are written as
/// `groups` package partonomies, annotations as identifiers.org URIs and the
/// `"sbo"` annotation as `sboTerm`. Species compartments missing from
/// [`Model::compartments`] are added to the file's compartments.
pub fn to_string(model: &Model) -> Result<String, Error> {
    model.validate()?;
    if model.reactions.is_empty() {
        return Err(sbml_error("SBML export requires at least one reaction"));
    }
    let met_ids: Vec<String> = model.metabolites.iter().map(|m| sid("M_", &m.id)).collect();
    let rxn_ids: Vec<String> = model.reactions.iter().map(|r| sid("R_", &r.id)).collect();
    let gene_ids: Vec<String> = model.genes.iter().map(|g| sid("G_", &g.id)).collect();
    let mut params = Params { list: Vec::new(), shared: Vec::new(), used: HashSet::new() };
    params.used.extend(met_ids.iter().chain(&rxn_ids).chain(&gene_ids).cloned());
    params.used.insert(UNITS.to_string());
    let model_id = params.unprefixed(&model.id)?;
    let constraint_ids = model.constraints.iter().map(|c| params.unprefixed(&c.id)).collect::<Result<Vec<_>, _>>()?;
    let mut compartments = indexmap::IndexMap::new();
    for c in &model.compartments {
        if compartments.insert(c.id.as_str(), (c.name.as_str(), params.unprefixed(&c.id)?)).is_some() {
            return Err(sbml_error(format!("duplicate compartment {:?}", c.id)));
        }
    }
    for m in &model.metabolites {
        if !m.compartment.is_empty() && !compartments.contains_key(m.compartment.as_str()) {
            compartments.insert(&m.compartment, ("", params.unprefixed(&m.compartment)?));
        }
    }

    for (id, value) in [("cobra_default_lb", -1000.0), ("cobra_default_ub", 1000.0), ("cobra_0_bound", 0.0)] {
        params.add_shared(id, value);
    }
    let bounds: Vec<(String, String)> = model
        .reactions
        .iter()
        .zip(&rxn_ids)
        .map(|(r, id)| {
            (params.bound(r.lower_bound, &format!("{id}_lower_bound")), params.bound(r.upper_bound, &format!("{id}_upper_bound")))
        })
        .collect();
    // (lower, upper, coefficients)
    let constraint_params: Vec<(String, String, Vec<String>)> = model
        .constraints
        .iter()
        .zip(&constraint_ids)
        .map(|(c, id)| {
            let lower = params.bound(c.lower_bound, &format!("{id}_lower_bound"));
            let upper = params.bound(c.upper_bound, &format!("{id}_upper_bound"));
            let coefficients = c.reactions.iter().map(|&(j, a)| params.add(&format!("{id}_{}", rxn_ids[j]), a, "")).collect();
            (lower, upper, coefficients)
        })
        .collect();
    let objective_id = params.fresh("obj".into());
    let mut subsystems: Vec<(&str, Vec<usize>)> = Vec::new();
    for (j, r) in model.reactions.iter().enumerate() {
        if r.subsystem.is_empty() {
            continue;
        }
        match subsystems.iter_mut().find(|(s, _)| *s == r.subsystem) {
            Some((_, members)) => members.push(j),
            None => subsystems.push((&r.subsystem, vec![j])),
        }
    }
    let group_ids: Vec<String> = (1..=subsystems.len()).map(|n| params.fresh(format!("g{n}"))).collect();

    let constraints = !model.constraints.is_empty();
    let groups = !subsystems.is_empty();
    let mut x = Xml(Writer::new_with_indent(Vec::new(), b' ', 2));
    x.event(Event::Decl(BytesDecl::new("1.0", Some("UTF-8"), None)));
    x.start(
        "sbml",
        &[
            ("xmlns", CORE_NS),
            ("xmlns:fbc", if constraints { FBC_V3_NS } else { FBC_V2_NS }),
            ("xmlns:groups", if groups { GROUPS_NS } else { "" }),
            ("level", "3"),
            ("version", "1"),
            ("fbc:required", "false"),
            ("groups:required", if groups { "false" } else { "" }),
        ],
    );
    let (sbo, refs) = split_annotation(&model.annotation);
    let metaid = if refs.is_empty() { "" } else { "meta_model" };
    x.start("model", &[("id", &model_id), ("name", &model.name), ("fbc:strict", "true"), ("metaid", metaid), ("sboTerm", sbo)]);
    x.notes(&model.notes);
    if !refs.is_empty() {
        x.annotation(metaid, &refs);
    }

    x.start("listOfUnitDefinitions", &[]);
    x.start("unitDefinition", &[("id", UNITS)]);
    x.start("listOfUnits", &[]);
    for (kind, scale, multiplier, exponent) in [("mole", "-3", "1", "1"), ("gram", "0", "1", "-1"), ("second", "0", "3600", "-1")]
    {
        x.empty("unit", &[("kind", kind), ("exponent", exponent), ("scale", scale), ("multiplier", multiplier)]);
    }
    x.end("listOfUnits");
    x.end("unitDefinition");
    x.end("listOfUnitDefinitions");

    if !compartments.is_empty() {
        x.start("listOfCompartments", &[]);
        for (name, id) in compartments.values() {
            x.empty("compartment", &[("id", id), ("name", name), ("constant", "true")]);
        }
        x.end("listOfCompartments");
    }

    if !model.metabolites.is_empty() {
        x.start("listOfSpecies", &[]);
        for (m, id) in model.metabolites.iter().zip(&met_ids) {
            let (sbo, refs) = split_annotation(&m.annotation);
            let charge = m.charge.map(|c| c.to_string()).unwrap_or_default();
            let compartment = compartments.get(m.compartment.as_str()).map_or("", |(_, id)| id.as_str());
            let attrs = [
                ("id", id.as_str()),
                ("metaid", if refs.is_empty() { "" } else { id }),
                ("sboTerm", sbo),
                ("name", &m.name),
                ("compartment", compartment),
                ("hasOnlySubstanceUnits", "false"),
                ("boundaryCondition", "false"),
                ("constant", "false"),
                ("fbc:charge", &charge),
                ("fbc:chemicalFormula", m.formula.as_deref().unwrap_or_default()),
            ];
            let children = !refs.is_empty() || !m.notes.is_empty();
            x.open("species", &attrs, children);
            if children {
                x.notes(&m.notes);
                if !refs.is_empty() {
                    x.annotation(id, &refs);
                }
                x.end("species");
            }
        }
        x.end("listOfSpecies");
    }

    x.start("listOfParameters", &[]);
    for (id, value, sbo) in &params.list {
        x.empty("parameter", &[("id", id), ("sboTerm", sbo), ("value", &num(*value)), ("units", UNITS), ("constant", "true")]);
    }
    x.end("listOfParameters");

    if !model.reactions.is_empty() {
        x.start("listOfReactions", &[]);
        for (j, r) in model.reactions.iter().enumerate() {
            let id = &rxn_ids[j];
            let (sbo, refs) = split_annotation(&r.annotation);
            let attrs = [
                ("id", id.as_str()),
                ("metaid", if refs.is_empty() { "" } else { id }),
                ("sboTerm", sbo),
                ("name", &r.name),
                ("reversible", if r.lower_bound < 0.0 { "true" } else { "false" }),
                ("fast", "false"),
                ("fbc:lowerFluxBound", &bounds[j].0),
                ("fbc:upperFluxBound", &bounds[j].1),
            ];
            let children = !refs.is_empty() || !r.notes.is_empty() || !r.metabolites.is_empty() || r.gpr.is_some();
            x.open("reaction", &attrs, children);
            if !children {
                continue;
            }
            x.notes(&r.notes);
            if !refs.is_empty() {
                x.annotation(id, &refs);
            }
            for (list, sign) in [("listOfReactants", -1.0), ("listOfProducts", 1.0)] {
                let side: Vec<_> = r.metabolites.iter().filter(|(_, c)| c * sign > 0.0).collect();
                if side.is_empty() {
                    continue;
                }
                x.start(list, &[]);
                for &&(i, c) in &side {
                    x.empty(
                        "speciesReference",
                        &[("species", &met_ids[i]), ("stoichiometry", &num(c.abs())), ("constant", "true")],
                    );
                }
                x.end(list);
            }
            if let Some(gpr) = &r.gpr {
                x.start("fbc:geneProductAssociation", &[]);
                write_gpr(&mut x, gpr, &gene_ids);
                x.end("fbc:geneProductAssociation");
            }
            x.end("reaction");
        }
        x.end("listOfReactions");
    }

    // an objective needs at least one term, so a model without one has none
    let terms: Vec<usize> = (0..model.reactions.len()).filter(|&j| model.reactions[j].objective_coefficient != 0.0).collect();
    if !terms.is_empty() {
        x.start("fbc:listOfObjectives", &[("fbc:activeObjective", &objective_id)]);
        let kind = if model.maximize { "maximize" } else { "minimize" };
        x.start("fbc:objective", &[("fbc:id", &objective_id), ("fbc:type", kind)]);
        x.start("fbc:listOfFluxObjectives", &[]);
        for j in terms {
            let c = num(model.reactions[j].objective_coefficient);
            // required in fbc v3
            let v3 = if constraints { "linear" } else { "" };
            x.empty("fbc:fluxObjective", &[("fbc:reaction", &rxn_ids[j]), ("fbc:coefficient", &c), ("fbc:variableType", v3)]);
        }
        x.end("fbc:listOfFluxObjectives");
        x.end("fbc:objective");
        x.end("fbc:listOfObjectives");
    }

    if !model.genes.is_empty() {
        x.start("fbc:listOfGeneProducts", &[]);
        for (g, id) in model.genes.iter().zip(&gene_ids) {
            let (sbo, refs) = split_annotation(&g.annotation);
            let attrs = [
                ("fbc:id", id.as_str()),
                ("metaid", if refs.is_empty() { "" } else { id }),
                ("sboTerm", sbo),
                ("fbc:name", &g.name),
                ("fbc:label", &g.id),
            ];
            let children = !refs.is_empty() || !g.notes.is_empty();
            x.open("fbc:geneProduct", &attrs, children);
            if children {
                x.notes(&g.notes);
                if !refs.is_empty() {
                    x.annotation(id, &refs);
                }
                x.end("fbc:geneProduct");
            }
        }
        x.end("fbc:listOfGeneProducts");
    }

    if constraints {
        x.start("fbc:listOfUserDefinedConstraints", &[]);
        for (k, c) in model.constraints.iter().enumerate() {
            let (lower, upper, coefficients) = &constraint_params[k];
            let attrs = [
                ("fbc:id", constraint_ids[k].as_str()),
                ("fbc:name", &c.name),
                ("fbc:lowerBound", lower),
                ("fbc:upperBound", upper),
            ];
            x.open("fbc:userDefinedConstraint", &attrs, !c.reactions.is_empty());
            if c.reactions.is_empty() {
                continue;
            }
            x.start("fbc:listOfUserDefinedConstraintComponents", &[]);
            for (&(j, _), coefficient) in c.reactions.iter().zip(coefficients) {
                x.empty(
                    "fbc:userDefinedConstraintComponent",
                    &[("fbc:coefficient", coefficient), ("fbc:variable", &rxn_ids[j]), ("fbc:variableType", "linear")],
                );
            }
            x.end("fbc:listOfUserDefinedConstraintComponents");
            x.end("fbc:userDefinedConstraint");
        }
        x.end("fbc:listOfUserDefinedConstraints");
    }

    if groups {
        x.start("groups:listOfGroups", &[]);
        for ((name, members), id) in subsystems.iter().zip(&group_ids) {
            x.start("groups:group", &[("groups:id", id), ("groups:name", name), ("groups:kind", "partonomy")]);
            x.start("groups:listOfMembers", &[]);
            for &j in members {
                x.empty("groups:member", &[("groups:idRef", &rxn_ids[j])]);
            }
            x.end("groups:listOfMembers");
            x.end("groups:group");
        }
        x.end("groups:listOfGroups");
    }

    x.end("model");
    x.end("sbml");
    let mut bytes = x.0.into_inner();
    bytes.push(b'\n');
    Ok(String::from_utf8(bytes).expect("XML was written from UTF-8 strings"))
}

fn write_gpr(x: &mut Xml, gpr: &Gpr, gene_ids: &[String]) {
    match gpr {
        Gpr::Gene(g) => x.empty("fbc:geneProductRef", &[("fbc:geneProduct", &gene_ids[*g])]),
        Gpr::And(xs) | Gpr::Or(xs) => {
            let name = if matches!(gpr, Gpr::And(_)) { "fbc:and" } else { "fbc:or" };
            x.start(name, &[]);
            for g in xs {
                write_gpr(x, g, gene_ids);
            }
            x.end(name);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn objective_terms_use_original_ids_and_accumulate_in_order() {
        let xml = r#"<sbml><model><listOfReactions>
            <reaction id="R_x__45__y"/><reaction id="R_z"/>
            </listOfReactions><listOfObjectives activeObjective="b">
            <objective id="a"><fluxObjective reaction="R_z" coefficient="7"/></objective>
            <objective id="b"><fluxObjective reaction="R_x__45__y" coefficient="2"/>
            <fluxObjective reaction="missing"/><fluxObjective reaction="R_x__45__y" coefficient="3"/>
            </objective></listOfObjectives></model></sbml>"#;
        let result = parse_with(xml, &SbmlOptions::default()).unwrap();
        assert_eq!(result.model.reactions[0].objective_coefficient, 5.0);
        assert_eq!(result.model.reactions[1].objective_coefficient, 0.0);
        assert!(result.warnings.iter().any(|w| w == "objective reaction missing not in model"));
    }

    #[test]
    fn id_decoding() {
        assert_eq!(decode("glc__D_e"), "glc__D_e");
        assert_eq!(decode("EX_glc__40__e__41__"), "EX_glc(e)");
        assert_eq!(decode("a__x__b"), "a__x__b");
        assert_eq!(miriam("https://identifiers.org/kegg.compound/C00031"), Some(("kegg.compound".into(), "C00031".into())));
        assert_eq!(miriam("http://identifiers.org/CHEBI:4167"), Some(("CHEBI".into(), "4167".into())));
        assert_eq!(miriam("urn:miriam:obo.chebi:CHEBI%3A4167"), Some(("obo.chebi".into(), "CHEBI:4167".into())));
    }

    #[test]
    fn id_encoding() {
        assert_eq!(sid("M_", "glc__D_e"), "M_glc__D_e");
        assert_eq!(sid("R_", "EX_glc(e)"), "R_EX_glc__40__e__41__");
        assert_eq!(sid("", "3pg"), "__51__pg");
        assert_eq!(sid("", "c"), "c");
        for id in ["glc__D_e", "EX_glc(e)", "a_(", "x__65__y", "_", "__", "a__1", "ü-ö", "3pg", "a b.c", "1__2__3", "__9"] {
            for prefix in ["", "M_"] {
                let s = sid(prefix, id);
                let first = s.chars().next().unwrap();
                assert!(first.is_ascii_alphabetic() || first == '_', "{s}");
                assert!(s.chars().all(|c| c.is_ascii_alphanumeric() || c == '_'), "{s}");
                assert_eq!(decode(&s[prefix.len()..]), id, "{s}");
            }
        }
        assert_eq!(num(f64::NEG_INFINITY), "-INF");
        assert_eq!(num(-1000.0), "-1000");
        assert_eq!(num(1e300).parse::<f64>().unwrap(), 1e300);
    }

    #[test]
    fn xml_attributes_preserve_whitespace_and_omit_empty_values() {
        let mut x = Xml(Writer::new_with_indent(Vec::new(), b' ', 2));
        x.empty("item", &[("name", "a<&>\"'\n\r\t"), ("empty", "")]);
        assert_eq!(x.0.into_inner(), br#"<item name="a&lt;&amp;&gt;&quot;&apos;&#10;&#13;&#9;"/>"#);
    }
}
