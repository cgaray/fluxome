//! COBRA JSON, as written by cobrapy's `save_json_model` and served by BiGG.
//!
//! Missing objective direction means maximize. For minimization Fluxome
//! writes the extension `"objective_direction": "min"`.
//! Metabolites used by reactions but not listed are added in order of use.
//!
//! Extension: [`crate::Constraint`]s are kept in a top-level `constraints`
//! list (`id`, `name`, `reactions` as `{reaction id: coefficient}`,
//! `lower_bound`, `upper_bound`; missing bounds are infinite). It is omitted
//! when a model has none.

use serde::{Deserialize, Serialize};
use serde_json::{Map, Value};

use crate::model::{Annotation, Note, Notes};
use crate::{Compartment, Constraint, Error, Gene, Metabolite, Model, Reaction};

#[derive(Default, Deserialize, Serialize)]
enum Direction {
    #[default]
    #[serde(rename = "max", alias = "maximize")]
    Max,
    #[serde(rename = "min", alias = "minimize")]
    Min,
}

impl Direction {
    fn is_max(&self) -> bool {
        matches!(self, Self::Max)
    }
}

// A normal JSON map silently overwrites earlier values for the same key.
fn unique_map<'de, D: serde::Deserializer<'de>>(d: D) -> Result<Map<String, Value>, D::Error> {
    struct Unique;
    impl<'de> serde::de::Visitor<'de> for Unique {
        type Value = Map<String, Value>;

        fn expecting(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
            f.write_str("an object with unique keys")
        }

        fn visit_map<A: serde::de::MapAccess<'de>>(self, mut input: A) -> Result<Self::Value, A::Error> {
            let mut map = Map::new();
            while let Some(key) = input.next_key::<String>()? {
                if map.contains_key(&key) {
                    return Err(serde::de::Error::custom(format!("duplicate key {key:?}")));
                }
                map.insert(key, input.next_value()?);
            }
            Ok(map)
        }
    }
    d.deserialize_map(Unique)
}

#[derive(Deserialize, Serialize)]
struct JsonModel {
    #[serde(default)]
    id: String,
    #[serde(default, deserialize_with = "text", skip_serializing_if = "String::is_empty")]
    name: String,
    #[serde(default, deserialize_with = "unique_map", skip_serializing_if = "Map::is_empty")]
    annotation: Map<String, Value>,
    #[serde(default, deserialize_with = "unique_map", skip_serializing_if = "Map::is_empty")]
    notes: Map<String, Value>,
    #[serde(default, deserialize_with = "unique_map")]
    compartments: Map<String, Value>,
    #[serde(default, skip_serializing_if = "Direction::is_max")]
    objective_direction: Direction,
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
    #[serde(default, deserialize_with = "text", skip_serializing_if = "String::is_empty")]
    name: String,
    #[serde(deserialize_with = "unique_map")]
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

/// JSON has no infinity. Infinite bounds are written as cobrapy writes them,
/// `"inf"` and `"-inf"`; reading also takes `null` (and `"Infinity"`), which
/// becomes NaN here and the field's own infinity in the reader.
mod infinite {
    use serde::de::Error;
    use serde::{Deserialize, Deserializer, Serializer};
    use serde_json::Value;

    pub fn serialize<S: Serializer>(x: &f64, s: S) -> Result<S::Ok, S::Error> {
        match *x {
            f64::INFINITY => s.serialize_str("inf"),
            f64::NEG_INFINITY => s.serialize_str("-inf"),
            x => s.serialize_f64(x),
        }
    }

    pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<f64, D::Error> {
        match Value::deserialize(d)? {
            Value::Null => Ok(f64::NAN),
            Value::Number(n) => n.as_f64().ok_or_else(|| D::Error::custom(format!("bound {n} is not a number"))),
            Value::String(t) => match t.to_ascii_lowercase().as_str() {
                "inf" | "+inf" | "infinity" | "+infinity" => Ok(f64::INFINITY),
                "-inf" | "-infinity" => Ok(f64::NEG_INFINITY),
                _ => Err(D::Error::custom(format!("bound {t:?} is not a number"))),
            },
            v => Err(D::Error::custom(format!("bound {v} is not a number"))),
        }
    }
}

/// A bound read as `null` (NaN) is the field's infinity.
fn or_infinite(x: f64, inf: f64) -> f64 {
    if x.is_nan() { inf } else { x }
}

/// cobrapy writes `null` for a missing name; read it as empty.
fn text<'de, D: serde::Deserializer<'de>>(d: D) -> Result<String, D::Error> {
    Ok(Option::<String>::deserialize(d)?.unwrap_or_default())
}

// Accept integer-valued floats on input. The COBRA draft-04 schema requires
// an integer token on output. The writer always starts from an i32.
fn integer_charge<S: serde::Serializer>(charge: &Option<f64>, serializer: S) -> Result<S::Ok, S::Error> {
    charge.map(|c| c as i32).serialize(serializer)
}

#[derive(Deserialize, Serialize)]
struct JsonMetabolite {
    id: String,
    #[serde(default, deserialize_with = "text")]
    name: String,
    #[serde(default, deserialize_with = "text")]
    compartment: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    formula: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    #[serde(serialize_with = "integer_charge")]
    charge: Option<f64>,
    #[serde(default, deserialize_with = "unique_map", skip_serializing_if = "Map::is_empty")]
    annotation: Map<String, Value>,
    #[serde(default, deserialize_with = "unique_map", skip_serializing_if = "Map::is_empty")]
    notes: Map<String, Value>,
}

#[derive(Deserialize, Serialize)]
struct JsonReaction {
    id: String,
    #[serde(default, deserialize_with = "text")]
    name: String,
    #[serde(default, deserialize_with = "unique_map")]
    metabolites: Map<String, Value>,
    #[serde(default, with = "infinite")]
    lower_bound: f64,
    #[serde(default = "default_upper_bound", with = "infinite")]
    upper_bound: f64,
    #[serde(default, deserialize_with = "text")]
    gene_reaction_rule: String,
    #[serde(default, skip_serializing_if = "is_zero")]
    objective_coefficient: f64,
    #[serde(default, deserialize_with = "text", skip_serializing_if = "String::is_empty")]
    subsystem: String,
    #[serde(default, deserialize_with = "unique_map", skip_serializing_if = "Map::is_empty")]
    annotation: Map<String, Value>,
    #[serde(default, deserialize_with = "unique_map", skip_serializing_if = "Map::is_empty")]
    notes: Map<String, Value>,
}

#[derive(Deserialize, Serialize)]
struct JsonGene {
    id: String,
    #[serde(default, deserialize_with = "text")]
    name: String,
    #[serde(default, deserialize_with = "unique_map", skip_serializing_if = "Map::is_empty")]
    annotation: Map<String, Value>,
    #[serde(default, deserialize_with = "unique_map", skip_serializing_if = "Map::is_empty")]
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
    model.annotation = annotation_from(json.annotation);
    model.notes = notes_from(json.notes);
    model.maximize = json.objective_direction.is_max();
    model.compartments = json
        .compartments
        .into_iter()
        .map(|(id, name)| Compartment { id, name: name.as_str().unwrap_or_default().to_string() })
        .collect();
    for m in json.metabolites {
        model.add_metabolite(Metabolite {
            charge: m.charge.map(|c| super::charge(&m.id, c)).transpose()?,
            id: m.id,
            name: m.name,
            compartment: m.compartment,
            formula: m.formula.filter(|f| !f.is_empty()),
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
            lower_bound: or_infinite(r.lower_bound, f64::NEG_INFINITY),
            upper_bound: or_infinite(r.upper_bound, f64::INFINITY),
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
        model.add_constraint(Constraint {
            id: c.id,
            name: c.name,
            reactions,
            lower_bound: or_infinite(c.lower_bound, f64::NEG_INFINITY),
            upper_bound: or_infinite(c.upper_bound, f64::INFINITY),
        })?;
    }
    model.validate()?;
    Ok(model)
}

pub fn to_string(model: &Model) -> Result<String, Error> {
    model.validate()?;
    let json = JsonModel {
        objective_direction: if model.maximize { Direction::Max } else { Direction::Min },
        id: model.id.clone(),
        name: model.name.clone(),
        annotation: annotation_to(&model.annotation),
        notes: notes_to(&model.notes),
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
