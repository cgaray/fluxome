//! The server end to end over stdio: every listed tool is called, in every
//! filter mode, and bad arguments fail before any file is read.

use std::collections::BTreeSet;
use std::io::{BufRead, BufReader, Write};
use std::path::PathBuf;
use std::process::{Child, ChildStdin, Command, Stdio};
use std::sync::mpsc::{Receiver, channel};
use std::time::Duration;

/// How long one request may take before the test fails instead of hanging.
const TIMEOUT: Duration = Duration::from_secs(120);

use serde_json::{Value, json};

fn data(name: &str) -> String {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../fluxome/tests/data").join(name).to_string_lossy().into_owned()
}

/// A scratch directory, removed when dropped.
struct Scratch(PathBuf);

impl Scratch {
    fn new(tag: &str) -> Scratch {
        let dir = std::env::temp_dir().join(format!("fluxome-mcp-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).expect("a scratch directory");
        Scratch(dir)
    }

    fn path(&self, name: &str) -> String {
        self.0.join(name).to_string_lossy().into_owned()
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

struct Client {
    child: Child,
    stdin: ChildStdin,
    lines: Receiver<String>,
    next: u64,
    instructions: String,
}

impl Client {
    fn start(args: &[&str]) -> Client {
        let mut child = Command::new(env!("CARGO_BIN_EXE_fluxome-mcp"))
            .args(args)
            .env_remove("FLUXOME_MCP_TOOLSETS")
            .env_remove("FLUXOME_MCP_READ_ONLY")
            .env_remove("FLUXOME_MCP_ROOT")
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::inherit())
            .spawn()
            .expect("the server starts");
        let stdin = child.stdin.take().expect("stdin");
        let stdout = BufReader::new(child.stdout.take().expect("stdout"));
        let (tx, lines) = channel();
        std::thread::spawn(move || {
            for line in stdout.lines().map_while(Result::ok) {
                if tx.send(line).is_err() {
                    break;
                }
            }
        });
        let mut c = Client { child, stdin, lines, next: 0, instructions: String::new() };
        let init = c.request(
            "initialize",
            json!({"protocolVersion": "2025-06-18", "capabilities": {}, "clientInfo": {"name": "test", "version": "0"}}),
        );
        c.instructions = init["result"]["instructions"].as_str().expect("instructions").to_string();
        c.notify("notifications/initialized");
        c
    }

    fn notify(&mut self, method: &str) {
        writeln!(self.stdin, "{}", json!({"jsonrpc": "2.0", "method": method})).expect("write");
    }

    /// The whole JSON-RPC response.
    fn request(&mut self, method: &str, params: Value) -> Value {
        self.next += 1;
        let id = self.next;
        writeln!(self.stdin, "{}", json!({"jsonrpc": "2.0", "id": id, "method": method, "params": params})).expect("write");
        loop {
            let line = self.lines.recv_timeout(TIMEOUT).unwrap_or_else(|e| panic!("{method}: no response ({e})"));
            let v: Value = serde_json::from_str(&line).expect("a JSON-RPC message");
            if v["id"] == json!(id) {
                return v;
            }
        }
    }

    fn tools(&mut self) -> Vec<Value> {
        self.request("tools/list", json!({}))["result"]["tools"].as_array().expect("tools").clone()
    }

    fn names(&mut self) -> BTreeSet<String> {
        self.tools().iter().map(|t| t["name"].as_str().expect("a name").to_string()).collect()
    }

    /// `(is_error, text)` of a tool call that reached the tool.
    fn call(&mut self, name: &str, args: Value) -> (bool, String) {
        let r = self.request("tools/call", json!({"name": name, "arguments": args}));
        let result = &r["result"];
        assert!(result.is_object(), "{name}: expected a tool result, got {r}");
        let text = result["content"][0]["text"].as_str().expect("text content").to_string();
        (result["isError"] == json!(true), text)
    }

    fn ok(&mut self, name: &str, args: Value) -> Value {
        let (error, text) = self.call(name, args);
        assert!(!error, "{name} failed: {text}");
        serde_json::from_str(&text).unwrap_or_else(|e| panic!("{name}: not JSON ({e}): {text}"))
    }
}

impl Drop for Client {
    fn drop(&mut self) {
        let _ = self.child.kill();
        let _ = self.child.wait();
    }
}

/// Arguments that make each tool succeed quickly, and a key its result must
/// have. Every listed tool needs an entry.
fn case(tool: &str, scratch: &Scratch) -> Option<(Value, &'static str)> {
    let ecoli = data("e_coli_core.json");
    let toy = data("eflux_toy.json");
    let expr = data("eflux_toy_control.tsv");
    Some(match tool {
        "describe_model" => (json!({"model": ecoli}), "medium"),
        "search_model" => (json!({"model": ecoli, "query": "glc", "limit": 3}), "matches"),
        "get_entities" => (json!({"model": ecoli, "ids": ["PGK", "atp_c", "b0008"]}), "entities"),
        "check_model" => (json!({"model": ecoli, "quick": true}), "checks"),
        "optimize_fluxes" => (json!({"model": ecoli, "bounds": {"EX_o2_e": [0, null]}, "limit": 5}), "fluxes"),
        "run_pfba" => (json!({"model": ecoli, "summary": true}), "uptake"),
        "compute_flux_ranges" => (json!({"model": ecoli, "reactions": ["PGK", "PFK"], "fraction": 0.9}), "ranges"),
        "simulate_deletions" => (json!({"model": ecoli, "ids": ["b1779", "b0008"], "method": "moma"}), "deletions"),
        "sample_fluxes" => (json!({"model": ecoli, "samples": 20, "thinning": 2, "seed": 1, "limit": 5}), "stats"),
        "compute_envelope" => (json!({"model": ecoli, "target": "EX_ac_e", "points": 3}), "points"),
        "compute_phase_plane" => (json!({"model": ecoli, "x": "EX_glc__D_e", "y": "EX_o2_e", "points": 3}), "objective"),
        "simulate_dfba" => (
            json!({"model": ecoli, "metabolites": {"EX_glc__D_e": 10}, "uptakes": {"EX_glc__D_e": [10, 0.015]}, "step": 0.5, "until": 2}),
            "points",
        ),
        "simulate_community" => (json!({"models": [ecoli, ecoli], "names": ["a", "b"]}), "abundances"),
        "find_minimal_medium" => (json!({"model": ecoli, "growth": 0.1}), "media"),
        "fill_gaps" => (json!({"model": ecoli, "universal": ecoli}), "solutions"),
        "design_knockouts" => {
            (json!({"model": ecoli, "target": "EX_succ_e", "candidates": ["PFL", "ACKr", "LDH_D"]}), "knockouts")
        }
        "run_eflux" => (json!({"model": toy, "expression": expr}), "fluxes"),
        "run_gimme" => (json!({"model": toy, "expression": expr}), "threshold"),
        "run_imat" => (json!({"model": toy, "expression": expr}), "thresholds"),
        "find_consistent_reactions" => (json!({"model": ecoli, "limit": 3}), "consistent"),
        "write_model" => {
            let out = scratch.path(&format!("out-{}.json", scratch.0.read_dir().map_or(0, |d| d.count())));
            (json!({"model": ecoli, "out": out, "knockouts": ["PGK"]}), "wrote")
        }
        _ => return None,
    })
}

const MODES: &[&[&str]] = &[
    &[],
    &["--read-only"],
    &["--toolsets", "inspect"],
    &["--toolsets", "analyze"],
    &["--toolsets", "design"],
    &["--toolsets", "context"],
    &["--toolsets", "write"],
    &["--toolsets", "inspect,write", "--read-only"],
];

const ALL: [&str; 21] = [
    "describe_model",
    "search_model",
    "get_entities",
    "check_model",
    "optimize_fluxes",
    "run_pfba",
    "compute_flux_ranges",
    "simulate_deletions",
    "sample_fluxes",
    "compute_envelope",
    "compute_phase_plane",
    "simulate_dfba",
    "simulate_community",
    "find_minimal_medium",
    "fill_gaps",
    "design_knockouts",
    "run_eflux",
    "run_gimme",
    "run_imat",
    "find_consistent_reactions",
    "write_model",
];

#[test]
fn every_listed_tool_has_a_case() {
    let scratch = Scratch::new("cases");
    let listed = Client::start(&[]).names();
    let missing: Vec<&String> = listed.iter().filter(|t| case(t, &scratch).is_none()).collect();
    assert!(missing.is_empty(), "tools without a test case: {missing:?}");
    let expected: BTreeSet<String> = ALL.iter().map(|s| s.to_string()).collect();
    assert_eq!(listed, expected, "the default listing changed; update ALL and the cases");
}

#[test]
fn listings_are_strict_and_annotated() {
    for t in Client::start(&[]).tools() {
        let name = t["name"].as_str().unwrap();
        let schema = &t["inputSchema"];
        assert_eq!(schema["type"], "object", "{name}");
        assert_eq!(schema["additionalProperties"], false, "{name}");
        for k in ["anyOf", "oneOf", "allOf", "$defs", "$schema"] {
            assert!(schema.get(k).is_none(), "{name}: root {k}");
        }
        let desc = t["description"].as_str().unwrap();
        assert!(desc.len() < 250, "{name}: description is {} chars", desc.len());
        let a = &t["annotations"];
        let writes = name == "write_model";
        assert_eq!(a["readOnlyHint"], !writes, "{name}");
        assert_eq!(a["destructiveHint"], false, "{name}");
        assert_eq!(a["openWorldHint"], false, "{name}");
        assert!(name.split('_').count() >= 2, "{name}: not verb_noun");
    }
}

#[test]
fn every_tool_runs_in_every_mode() {
    let scratch = Scratch::new("modes");
    for mode in MODES {
        let mut c = Client::start(mode);
        let listed = c.names();
        let read_only = mode.contains(&"--read-only");
        assert!(!listed.is_empty(), "{mode:?}: nothing listed");
        if read_only {
            assert!(!listed.contains("write_model"), "{mode:?}");
            assert!(c.instructions.contains("cannot write"), "{mode:?}");
        }
        for name in ALL {
            let shown = listed.contains(name);
            // the instructions name exactly the tools that are listed
            assert_eq!(c.instructions.contains(name), shown, "{mode:?}: instructions and {name}");
            if !shown {
                let r = c.request("tools/call", json!({"name": name, "arguments": {}}));
                assert!(r["error"].is_object(), "{mode:?}: hidden {name} was callable: {r}");
                continue;
            }
            let (args, key) = case(name, &scratch).expect("a case");
            let v = c.ok(name, args);
            assert!(v.get(key).is_some(), "{mode:?} {name}: no {key:?} in {v}");
        }
    }
}

#[test]
fn unknown_and_out_of_range_arguments_fail_before_reading_files() {
    let scratch = Scratch::new("args");
    let mut c = Client::start(&[]);
    let limited: BTreeSet<String> = c
        .tools()
        .iter()
        .filter(|t| t["inputSchema"]["properties"].get("limit").is_some())
        .map(|t| t["name"].as_str().unwrap().to_string())
        .collect();
    assert!(limited.len() > 10);
    for name in ALL {
        let (mut args, _) = case(name, &scratch).expect("a case");
        // a model that does not exist: an error about it would mean the file was opened
        for key in ["model", "models"] {
            if args.get(key).is_some() {
                args[key] = if key == "models" { json!(["missing.json", "missing.json"]) } else { json!("missing.json") };
            }
        }
        args["no_such_argument"] = json!(1);
        let (error, text) = c.call(name, args.clone());
        assert!(error && text.contains("unknown argument no_such_argument"), "{name}: {text}");

        args.as_object_mut().unwrap().remove("no_such_argument");
        if limited.contains(name) {
            args["limit"] = json!(-1);
            let (error, text) = c.call(name, args);
            assert!(error && text.contains("out of range"), "{name}: {text}");
        }
    }
    let (error, text) = c.call("optimize_fluxes", json!({"model": data("e_coli_core.json"), "limit": "many"}));
    assert!(error && text.starts_with("invalid arguments"), "{text}");
}

#[test]
fn results_are_compact() {
    let mut c = Client::start(&[]);
    let v = c.ok("optimize_fluxes", json!({"model": data("e_coli_core.json"), "limit": 3}));
    assert_eq!(v["fluxes"].as_object().unwrap().len(), 3);
    assert!(v["fluxes_omitted"].as_u64().unwrap() > 0);
    // six significant digits
    let z = v["objective"].as_f64().unwrap();
    assert!(format!("{z}").len() <= 8, "{z}");
    let text = c.call("get_entities", json!({"model": data("e_coli_core.json"), "ids": ["b0008"]})).1;
    assert!(!text.contains("null") && !text.contains("\"\""), "{text}");
}

#[test]
fn writes_never_overwrite_and_stay_inside_root() {
    let scratch = Scratch::new("write");
    let mut c = Client::start(&["--root", scratch.0.to_str().unwrap()]);
    let model = data("e_coli_core.json");
    std::fs::copy(&model, scratch.0.join("m.json")).unwrap();
    let v = c.ok("write_model", json!({"model": "m.json", "out": "pruned.xml", "consistent_only": true}));
    assert!(v["reactions"].as_u64().unwrap() > 0);
    assert!(scratch.0.join("pruned.xml").exists());
    let (error, text) = c.call("write_model", json!({"model": "m.json", "out": "pruned.xml"}));
    assert!(error && text.contains("never overwrites"), "{text}");
    let (error, text) = c.call("describe_model", json!({"model": model}));
    assert!(error && text.contains("outside"), "{text}");
    let (error, text) = c.call("write_model", json!({"model": "m.json", "out": "../escape.json"}));
    assert!(error && text.contains("outside"), "{text}");
}

#[test]
fn bad_options_are_refused() {
    let out = Command::new(env!("CARGO_BIN_EXE_fluxome-mcp")).args(["--toolsets", "nope"]).output().unwrap();
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("unknown toolset"));
}
