//! COBRA JSON, as written by cobrapy's `save_json_model` and served by BiGG.
//!
//! The format has no objective direction; models are read as maximizing.
//! Metabolites used by reactions but not listed are added in order of use.
//!
//! Extension: [`crate::Constraint`]s are kept in a top-level `constraints`
//! list (`id`, `name`, `reactions` as `{reaction id: coefficient}`,
//! `lower_bound`, `upper_bound`; missing bounds are infinite). It is omitted
//! when a model has none, so such files stay plain cobrapy JSON.

use serde::{Deserialize, Serialize};
use serde_json::{Map, Value};

use crate::model::{Annotation, Note, Notes};
use crate::{Compartment, Constraint, Error, Gene, Metabolite, Model, Reaction};

#[derive(Deserialize, Serialize)]
struct JsonModel {
    #[serde(default)]
    id: String,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    name: String,
    #[serde(default)]
    compartments: Map<String, Value>,
    #[serde(default)]
    metabolites: Vec<JsonMetabolite>,
    reactions: Vec<JsonReaction>,
    #[serde(default)]
    genes: Vec<JsonGene>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    constraints: Vec<JsonConstraint>,
    #[serde(default, skip_deserializing)]
    version: String,
}

#[derive(Deserialize, Serialize)]
struct JsonConstraint {
    id: String,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    name: String,
    reactions: Map<String, Value>,
    #[serde(default = "neg_inf", with = "infinite")]
    lower_bound: f64,
    #[serde(default = "pos_inf", with = "infinite")]
    upper_bound: f64,
}

fn neg_inf() -> f64 {
    f64::NEG_INFINITY
}

fn pos_inf() -> f64 {
    f64::INFINITY
}

/// JSON has no infinity: infinite bounds are written as `null`.
mod infinite {
    use serde::{Deserialize, Deserializer, Serializer};

    pub fn serialize<S: Serializer>(x: &f64, s: S) -> Result<S::Ok, S::Error> {
        if x.is_finite() { s.serialize_f64(*x) } else { s.serialize_none() }
    }

    /// `null` is read as NaN here; the reader turns it into the field's
    /// infinity.
    pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<f64, D::Error> {
        Ok(Option::<f64>::deserialize(d)?.unwrap_or(f64::NAN))
    }
}

#[derive(Deserialize, Serialize)]
struct JsonMetabolite {
    id: String,
    #[serde(default)]
    name: String,
    #[serde(default)]
    compartment: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    formula: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    charge: Option<f64>,
    #[serde(default, skip_serializing_if = "Map::is_empty")]
    annotation: Map<String, Value>,
    #[serde(default, skip_serializing_if = "Map::is_empty")]
    notes: Map<String, Value>,
}

#[derive(Deserialize, Serialize)]
struct JsonReaction {
    id: String,
    #[serde(default)]
    name: String,
    #[serde(default)]
    metabolites: Map<String, Value>,
    #[serde(default)]
    lower_bound: f64,
    #[serde(default = "default_upper_bound")]
    upper_bound: f64,
    #[serde(default)]
    gene_reaction_rule: String,
    #[serde(default, skip_serializing_if = "is_zero")]
    objective_coefficient: f64,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    subsystem: String,
    #[serde(default, skip_serializing_if = "Map::is_empty")]
    annotation: Map<String, Value>,
    #[serde(default, skip_serializing_if = "Map::is_empty")]
    notes: Map<String, Value>,
}

#[derive(Deserialize, Serialize)]
struct JsonGene {
    id: String,
    #[serde(default)]
    name: String,
    #[serde(default, skip_serializing_if = "Map::is_empty")]
    annotation: Map<String, Value>,
    #[serde(default, skip_serializing_if = "Map::is_empty")]
    notes: Map<String, Value>,
}

fn default_upper_bound() -> f64 {
    1000.0
}

fn is_zero(x: &f64) -> bool {
    *x == 0.0
}

/// Annotation values may be a string or a list of strings.
fn annotation_from(map: Map<String, Value>) -> Annotation {
    map.into_iter()
        .map(|(k, v)| {
            let values = match v {
                Value::String(s) => vec![s],
                Value::Array(xs) => xs
                    .into_iter()
                    .map(|x| match x {
                        Value::String(s) => s,
                        x => x.to_string(),
                    })
                    .collect(),
                v => vec![v.to_string()],
            };
            (k, values)
        })
        .collect()
}

fn annotation_to(a: &Annotation) -> Map<String, Value> {
    a.iter()
        .map(|(k, vs)| {
            let v = match vs.as_slice() {
                [one] => Value::String(one.clone()),
                vs => Value::Array(vs.iter().cloned().map(Value::String).collect()),
            };
            (k.clone(), v)
        })
        .collect()
}

/// Notes are text or lists of text; other JSON values are kept as their
/// JSON text.
fn notes_from(map: Map<String, Value>) -> Notes {
    let text = |v: Value| match v {
        Value::String(s) => s,
        v => v.to_string(),
    };
    map.into_iter()
        .map(|(k, v)| {
            let note = match v {
                Value::Array(xs) => Note::List(xs.into_iter().map(text).collect()),
                v => Note::Text(text(v)),
            };
            (k, note)
        })
        .collect()
}

fn notes_to(notes: &Notes) -> Map<String, Value> {
    notes
        .iter()
        .map(|(k, n)| {
            let v = match n {
                Note::Text(s) => Value::String(s.clone()),
                Note::List(xs) => Value::Array(xs.iter().cloned().map(Value::String).collect()),
            };
            (k.clone(), v)
        })
        .collect()
}

pub fn parse(text: &str) -> Result<Model, Error> {
    let json: JsonModel = serde_json::from_str(text)?;
    let mut model = Model::new(json.id);
    model.name = json.name;
    model.compartments = json
        .compartments
        .into_iter()
        .map(|(id, name)| Compartment { id, name: name.as_str().unwrap_or_default().to_string() })
        .collect();
    for m in json.metabolites {
        model.add_metabolite(Metabolite {
            id: m.id,
            name: m.name,
            compartment: m.compartment,
            formula: m.formula.filter(|f| !f.is_empty()),
            charge: m.charge.map(|c| c.round() as i32),
            annotation: annotation_from(m.annotation),
            notes: notes_from(m.notes),
        })?;
    }
    for g in json.genes {
        model.add_gene(Gene { id: g.id, name: g.name, annotation: annotation_from(g.annotation), notes: notes_from(g.notes) })?;
    }
    for r in json.reactions {
        let mut metabolites = Vec::with_capacity(r.metabolites.len());
        for (id, coef) in r.metabolites {
            let coef = coef.as_f64().ok_or_else(|| Error::Model(format!("reaction {}: bad coefficient for {id}", r.id)))?;
            let i = match model.metabolite_index(&id) {
                Some(i) => i,
                None => model.add_metabolite(Metabolite { id, ..Default::default() })?,
            };
            metabolites.push((i, coef));
        }
        let j = model.add_reaction(Reaction {
            id: r.id,
            name: r.name,
            metabolites,
            lower_bound: r.lower_bound,
            upper_bound: r.upper_bound,
            objective_coefficient: r.objective_coefficient,
            gpr: None,
            subsystem: r.subsystem,
            annotation: annotation_from(r.annotation),
            notes: notes_from(r.notes),
        })?;
        model.set_gene_rule(j, &r.gene_reaction_rule)?;
    }
    for c in json.constraints {
        let mut reactions = Vec::with_capacity(c.reactions.len());
        for (id, coef) in c.reactions {
            let coef = coef.as_f64().ok_or_else(|| Error::Model(format!("constraint {}: bad coefficient for {id}", c.id)))?;
            reactions.push((model.require_reaction(&id)?, coef));
        }
        let or = |x: f64, inf: f64| if x.is_nan() { inf } else { x };
        model.add_constraint(Constraint {
            id: c.id,
            name: c.name,
            reactions,
            lower_bound: or(c.lower_bound, f64::NEG_INFINITY),
            upper_bound: or(c.upper_bound, f64::INFINITY),
        })?;
    }
    Ok(model)
}

pub fn to_string(model: &Model) -> Result<String, Error> {
    let json = JsonModel {
        id: model.id.clone(),
        name: model.name.clone(),
        compartments: model.compartments.iter().map(|c| (c.id.clone(), Value::String(c.name.clone()))).collect(),
        metabolites: model
            .metabolites
            .iter()
            .map(|m| JsonMetabolite {
                id: m.id.clone(),
                name: m.name.clone(),
                compartment: m.compartment.clone(),
                formula: m.formula.clone(),
                charge: m.charge.map(f64::from),
                annotation: annotation_to(&m.annotation),
                notes: notes_to(&m.notes),
            })
            .collect(),
        reactions: model
            .reactions
            .iter()
            .enumerate()
            .map(|(j, r)| JsonReaction {
                id: r.id.clone(),
                name: r.name.clone(),
                metabolites: r.metabolites.iter().map(|&(i, c)| (model.metabolites[i].id.clone(), Value::from(c))).collect(),
                lower_bound: r.lower_bound,
                upper_bound: r.upper_bound,
                gene_reaction_rule: model.gene_rule(j),
                objective_coefficient: r.objective_coefficient,
                subsystem: r.subsystem.clone(),
                annotation: annotation_to(&r.annotation),
                notes: notes_to(&r.notes),
            })
            .collect(),
        genes: model
            .genes
            .iter()
            .map(|g| JsonGene {
                id: g.id.clone(),
                name: g.name.clone(),
                annotation: annotation_to(&g.annotation),
                notes: notes_to(&g.notes),
            })
            .collect(),
        constraints: model
            .constraints
            .iter()
            .map(|c| JsonConstraint {
                id: c.id.clone(),
                name: c.name.clone(),
                reactions: c.reactions.iter().map(|&(j, a)| (model.reactions[j].id.clone(), Value::from(a))).collect(),
                lower_bound: c.lower_bound,
                upper_bound: c.upper_bound,
            })
            .collect(),
        version: "1".into(),
    };
    Ok(serde_json::to_string_pretty(&json)?)
}
