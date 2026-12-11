//! The fluxome playground's WebAssembly module: fluxome itself, behind a
//! JSON-in, JSON-out interface with no bindings generator, as in feasible's
//! playground. A Web Worker loads a model with `load` and runs analyses with
//! `dispatch`; the model stays here between calls.
//!
//! Calls take a buffer the caller filled after `alloc`, and leave their JSON
//! answer where `result_ptr` points (`[ptr, len]`), for the caller to read
//! and `dealloc`. Every answer has `"ok"`, and on failure `"error"`.

use std::cell::{RefCell, UnsafeCell};
use std::io::Read;

use fluxome::{Model, io};
use serde_json::{Value, json};

struct ResultSlot(UnsafeCell<[u32; 2]>);
// SAFETY: wasm32-unknown-unknown has one thread.
unsafe impl Sync for ResultSlot {}
static RESULT: ResultSlot = ResultSlot(UnsafeCell::new([0, 0]));

thread_local! {
    static MODEL: RefCell<Option<Model>> = const { RefCell::new(None) };
}

#[unsafe(no_mangle)]
pub extern "C" fn result_ptr() -> *const u32 {
    RESULT.0.get().cast::<u32>()
}

#[unsafe(no_mangle)]
pub extern "C" fn alloc(len: usize) -> *mut u8 {
    let mut buf = vec![0u8; len].into_boxed_slice();
    let ptr = buf.as_mut_ptr();
    std::mem::forget(buf);
    ptr
}

/// # Safety
/// `ptr` came from `alloc(len)`, or is the answer `result_ptr` points to,
/// and wasn't freed before.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn dealloc(ptr: *mut u8, len: usize) {
    if !ptr.is_null() && len > 0 {
        drop(unsafe { Box::from_raw(std::ptr::slice_from_raw_parts_mut(ptr, len)) });
    }
}

fn answer(result: Result<Value, String>) {
    let value = match result {
        Ok(mut v) => {
            v["ok"] = json!(true);
            v
        }
        Err(e) => json!({ "ok": false, "error": e }),
    };
    let bytes = value.to_string().into_bytes().into_boxed_slice();
    let len = bytes.len() as u32;
    let ptr = Box::into_raw(bytes) as *mut u8 as u32;
    // SAFETY: one thread; the slot is only written here.
    unsafe { *RESULT.0.get() = [ptr, len] };
}

/// # Safety
/// `(ptr, len)` is a buffer from `alloc` holding the file's name, a NUL
/// byte, and the file's bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn load(ptr: *const u8, len: usize) {
    let buf = if len == 0 { &[][..] } else { unsafe { std::slice::from_raw_parts(ptr, len) } };
    answer(read_model(buf).map(|m| {
        let summary = describe(&m);
        MODEL.with(|cell| *cell.borrow_mut() = Some(m));
        summary
    }));
}

/// # Safety
/// `(ptr, len)` is a buffer from `alloc` holding a UTF-8 JSON request.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn dispatch(ptr: *const u8, len: usize) {
    let buf = if len == 0 { &[][..] } else { unsafe { std::slice::from_raw_parts(ptr, len) } };
    let request = std::str::from_utf8(buf).map_err(|e| e.to_string()).and_then(|s| serde_json::from_str::<Value>(s).map_err(|e| e.to_string()));
    answer(request.and_then(|r| handle(&r)));
}

/// Reads `name\0bytes` as JSON, SBML or MATLAB, gzipped or not, by the
/// name's extension, or else by the content.
fn read_model(buf: &[u8]) -> Result<Model, String> {
    let split = buf.iter().position(|&b| b == 0).ok_or("no file name")?;
    let name = String::from_utf8_lossy(&buf[..split]).to_lowercase();
    let mut bytes = buf[split + 1..].to_vec();
    let name = match name.strip_suffix(".gz") {
        Some(stem) => {
            let mut out = Vec::new();
            flate2::read::MultiGzDecoder::new(&bytes[..]).read_to_end(&mut out).map_err(|e| format!("{name}: {e}"))?;
            bytes = out;
            stem.to_string()
        }
        None => name,
    };
    let text = || String::from_utf8(bytes.clone()).map_err(|_| format!("{name} isn't text"));
    let model = if name.ends_with(".mat") || bytes.starts_with(b"MATLAB") {
        io::mat::parse(&bytes)
    } else if name.ends_with(".json") || bytes.trim_ascii_start().starts_with(b"{") {
        io::json::parse(&text()?)
    } else {
        io::sbml::parse(&text()?)
    };
    model.map_err(|e| e.to_string())
}

/// What the page shows of a model: its reactions (with equations, bounds and
/// rules), genes, exchanges and objective.
fn describe(m: &Model) -> Value {
    let reactions: Vec<Value> = (0..m.num_reactions())
        .map(|j| {
            let r = &m.reactions[j];
            json!({
                "id": r.id, "name": r.name, "equation": m.equation(j).unwrap_or_default(),
                "lower": finite(r.lower_bound), "upper": finite(r.upper_bound),
                "rule": m.gene_rule(j), "subsystem": r.subsystem, "objective": r.objective_coefficient,
            })
        })
        .collect();
    json!({
        "id": m.id, "name": m.name, "reactions": reactions,
        "metabolites": m.num_metabolites(), "genes": m.gene_ids().iter().collect::<Vec<_>>(),
        "exchanges": m.exchanges(), "maximize": m.maximize,
    })
}

/// JSON has no infinity: ±1e300 stands for it, as the page shows "inf".
fn finite(x: f64) -> f64 {
    x.clamp(-1e300, 1e300)
}

fn unbound(x: &Value) -> Option<f64> {
    x.as_f64().map(|v| if v >= 1e300 { f64::INFINITY } else if v <= -1e300 { f64::NEG_INFINITY } else { v })
}

/// The loaded model with the request's edits: `bounds` `{id: [lower,
/// upper]}`, knocked-out `genes` and `reactions`, and an `objective`
/// reaction to maximize.
fn edited(request: &Value) -> Result<Model, String> {
    let mut m = MODEL.with(|cell| cell.borrow().clone()).ok_or("no model loaded")?;
    let edits = &request["edits"];
    if let Some(bounds) = edits["bounds"].as_object() {
        for (id, b) in bounds {
            let j = m.require_reaction(id.as_str()).map_err(|e| e.to_string())?;
            let (lower, upper) = (unbound(&b[0]), unbound(&b[1]));
            let (Some(lower), Some(upper)) = (lower, upper) else {
                return Err(format!("{id}: bounds must be numbers"));
            };
            // feasible panics on these, so they never reach it
            if lower == f64::INFINITY || upper == f64::NEG_INFINITY {
                return Err(format!("{id}: a flux can't be at least +inf or at most -inf"));
            }
            if lower > upper {
                return Err(format!("{id}: lower bound {lower} above upper bound {upper}"));
            }
            m.reactions[j].lower_bound = lower;
            m.reactions[j].upper_bound = upper;
        }
    }
    let ids = |key: &str| -> Vec<String> {
        edits[key].as_array().map(|a| a.iter().filter_map(|v| v.as_str().map(str::to_string)).collect()).unwrap_or_default()
    };
    let genes = ids("genes");
    if !genes.is_empty() {
        m = m.without_genes(genes.iter().map(String::as_str)).map_err(|e| e.to_string())?;
    }
    let reactions = ids("reactions");
    if !reactions.is_empty() {
        m = m.without_reactions(reactions.iter().map(String::as_str)).map_err(|e| e.to_string())?;
    }
    if let Some(objective) = edits["objective"].as_str().filter(|s| !s.is_empty()) {
        m.maximize(objective).map_err(|e| e.to_string())?;
    }
    Ok(m)
}

/// More envelope points take seconds and then gigabytes.
const MAX_POINTS: f64 = 1000.0;

fn handle(request: &Value) -> Result<Value, String> {
    let action = request["action"].as_str().unwrap_or("");
    if action == "version" {
        return Ok(json!({ "version": env!("FLUXOME_VERSION") }));
    }
    let m = edited(request)?;
    let err = |e: fluxome::Error| e.to_string();
    let number = |key: &str, default: f64| request[key].as_f64().unwrap_or(default);
    Ok(match action {
        "fba" => {
            let s = m.fba().map_err(err)?;
            json!({ "objective": s.objective, "fluxes": s.fluxes, "reduced_costs": (0..m.num_reactions()).map(|j| s.reduced_cost(j).unwrap_or(f64::NAN)).collect::<Vec<_>>() })
        }
        "pfba" => {
            let s = m.pfba().fraction(number("fraction", 1.0)).run().map_err(err)?;
            json!({ "objective": s.objective, "fluxes": s.fluxes, "total": s.fluxes.iter().map(|v| v.abs()).sum::<f64>() })
        }
        "fva" => {
            let r = m.fva().fraction(number("fraction", 1.0)).run().map_err(err)?;
            // an unbounded range is ±1e300, as in `describe`; JSON has no infinity
            json!({ "ranges": r.iter().map(|(_, lo, hi)| [finite(lo), finite(hi)]).collect::<Vec<_>>() })
        }
        "deletions" => {
            let d = if request["target"] == "reactions" { m.deletions().reactions() } else { m.deletions() };
            let r = d.run().map_err(err)?;
            json!({ "wild_type": r.wild_type, "deletions": r.iter().map(|d| json!({ "id": d.to_string(), "objective": d.objective, "relative": d.relative })).collect::<Vec<_>>() })
        }
        "envelope" => {
            let target = request["target"].as_str().ok_or("no target reaction")?;
            let points = number("points", 20.0);
            if !(1.0..=MAX_POINTS).contains(&points) {
                return Err(format!("points: between 1 and {MAX_POINTS}"));
            }
            let r = m.envelope(target).points(points as usize).run().map_err(err)?;
            json!({ "points": r.points.iter().map(|p| json!({ "x": p.x[0], "min": p.min.map(finite), "max": p.max.map(finite) })).collect::<Vec<_>>() })
        }
        "check" => {
            let r = m.check().run().map_err(err)?;
            json!({ "score": r.score(), "findings": r.findings.iter().map(|f| json!({ "title": f.title, "verdict": format!("{:?}", f.verdict()), "score": f.score, "summary": f.summary, "items": f.items })).collect::<Vec<_>>() })
        }
        other => return Err(format!("unknown action {other:?}")),
    })
}
