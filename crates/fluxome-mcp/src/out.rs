//! Compact results: rounded numbers, sorted and capped lists, no nulls.

use fluxome::{Model, Solution};
use serde_json::{Map, Value, json};

/// Fluxes this close to zero are zero.
pub const ZERO: f64 = 1e-9;

/// A number rounded to 6 significant digits, `-0` as `0`, and null when not
/// finite (an unbounded side or an infeasible point).
pub fn num(x: f64) -> Value {
    if !x.is_finite() {
        return Value::Null;
    }
    if x.abs() < ZERO {
        return json!(0);
    }
    let r: f64 = format!("{x:.5e}").parse().expect("a formatted float");
    if r.fract() == 0.0 && r.abs() < 1e15 { json!(r as i64) } else { json!(r) }
}

pub fn opt(x: Option<f64>) -> Value {
    x.map_or(Value::Null, num)
}

/// The first `limit` of `items`, and how many were left out.
pub fn cap<T>(mut items: Vec<T>, limit: usize) -> (Vec<T>, usize) {
    let omitted = items.len().saturating_sub(limit);
    items.truncate(limit);
    (items, omitted)
}

/// Inserts `omitted` when something was left out.
pub fn note_omitted(o: &mut Value, key: &str, omitted: usize) {
    if omitted > 0 {
        o[key] = json!(omitted);
    }
}

/// Nonzero fluxes, largest magnitude first, at most `limit`.
pub fn fluxes(sol: &Solution, limit: usize) -> (Map<String, Value>, usize) {
    let mut active: Vec<(&str, f64)> = sol.iter().filter(|(_, v)| v.abs() >= ZERO).collect();
    active.sort_by(|a, b| b.1.abs().total_cmp(&a.1.abs()));
    let (shown, omitted) = cap(active, limit);
    (shown.into_iter().map(|(id, v)| (id.to_string(), num(v))).collect(), omitted)
}

/// `{objective, fluxes, fluxes_omitted}`, plus `optimal: false` for a MILP
/// stopped at a limit.
pub fn solution(sol: &Solution, limit: usize) -> Value {
    let (f, omitted) = fluxes(sol, limit);
    let mut o = json!({"objective": num(sol.objective), "fluxes": f});
    note_omitted(&mut o, "fluxes_omitted", omitted);
    if !sol.optimal {
        o["optimal"] = json!(false);
    }
    o
}

/// What a solution takes up and secretes.
pub fn summary(m: &Model, sol: &Solution) -> Value {
    let s = m.summary(sol);
    let side = |v: &[fluxome::Exchange]| -> Vec<Value> {
        v.iter()
            .map(|e| json!({"metabolite": e.metabolite, "reaction": e.reaction, "rate": num(e.rate), "carbon_share": opt(e.carbon_share)}))
            .collect()
    };
    json!({"objective": num(s.objective), "uptake": side(&s.uptake), "secretion": side(&s.secretion)})
}

/// Drops null object entries and empty strings, recursively. Nulls inside
/// arrays stay: there they hold a place (an infeasible grid point).
pub fn strip(v: &mut Value) {
    match v {
        Value::Object(o) => {
            o.retain(|_, x| !x.is_null() && x.as_str() != Some(""));
            o.values_mut().for_each(strip);
        }
        Value::Array(a) => a.iter_mut().for_each(strip),
        _ => {}
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_are_short() {
        assert_eq!(num(0.873921967434), json!(0.873922));
        assert_eq!(num(-1e-12), json!(0));
        assert_eq!(num(1000.0), json!(1000));
        assert_eq!(num(f64::INFINITY), Value::Null);
        assert_eq!(num(-3.2e-7), json!(-3.2e-7));
    }

    #[test]
    fn strip_keeps_array_nulls() {
        let mut v = json!({"a": null, "b": "", "c": [null, 1], "d": {"e": null}});
        strip(&mut v);
        assert_eq!(v, json!({"c": [null, 1], "d": {}}));
    }
}
