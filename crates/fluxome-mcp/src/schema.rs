//! Compact, flat input schemas from the argument structs.

use schemars::JsonSchema;
use schemars::generate::SchemaSettings;
use serde_json::{Map, Value};

/// The input schema of `T`: a flat object with every subschema inlined,
/// no root `anyOf`/`oneOf`, no titles or number formats, and optional
/// fields typed without `null`.
pub fn of<T: JsonSchema>() -> Map<String, Value> {
    let settings = SchemaSettings::draft2020_12().with(|s| {
        s.inline_subschemas = true;
        s.meta_schema = None;
    });
    let schema = settings.into_generator().into_root_schema_for::<T>();
    let Value::Object(mut root) = schema.to_value() else { unreachable!("a schema object") };
    root.remove("title");
    root.remove("description");
    root.remove("$defs");
    clean(&mut root);
    if let Some(Value::Object(props)) = root.get_mut("properties") {
        for p in props.values_mut() {
            if let Value::Object(p) = p {
                drop_null(p);
            }
        }
    }
    root
}

/// Removes what costs tokens without telling a caller anything.
fn clean(o: &mut Map<String, Value>) {
    o.remove("format");
    o.remove("title");
    // a default an omitted field obviously has
    let implied = |d: &Value| match d {
        Value::Null => true,
        Value::Bool(b) => !b,
        Value::Array(a) => a.is_empty(),
        Value::Object(m) => m.is_empty(),
        _ => false,
    };
    if o.get("default").is_some_and(implied) {
        o.remove("default");
    }
    for v in o.values_mut() {
        match v {
            Value::Object(child) => clean(child),
            Value::Array(items) => {
                for item in items {
                    if let Value::Object(child) = item {
                        clean(child);
                    }
                }
            }
            _ => {}
        }
    }
}

/// `"type": ["number", "null"]` to `"type": "number"`, and
/// `anyOf: [X, {"type": "null"}]` to `X`: an optional field is one that is
/// left out, not one sent as null.
fn drop_null(p: &mut Map<String, Value>) {
    if let Some(Value::Array(types)) = p.get_mut("type") {
        types.retain(|t| t != "null");
        if types.len() == 1 {
            let t = types.remove(0);
            p.insert("type".into(), t);
        }
    }
    if let Some(Value::Array(alts)) = p.get("anyOf").cloned() {
        let rest: Vec<Value> = alts.into_iter().filter(|a| a.get("type") != Some(&Value::from("null"))).collect();
        if let [Value::Object(only)] = &rest[..] {
            p.remove("anyOf");
            for (k, v) in only {
                p.entry(k.clone()).or_insert_with(|| v.clone());
            }
        }
    }
}
