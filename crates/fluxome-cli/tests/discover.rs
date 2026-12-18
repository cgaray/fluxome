//! Finding ids, errors a program can read, and tab completion, through the
//! real binary.

use std::process::{Command, Output};

use serde_json::Value;

const MODEL: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../fluxome/tests/data/e_coli_core.xml");

fn fluxome(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_fluxome")).args(args).output().unwrap()
}

fn json(out: &Output) -> Value {
    serde_json::from_slice(&out.stdout).unwrap()
}

#[test]
fn file_errors_include_path_and_os_code() {
    let path = "missing file for error test.json";
    let expected = std::fs::read(path).unwrap_err();
    let out = fluxome(&["info", path, "--json"]);
    assert_eq!(out.status.code(), Some(1));
    let error = &json(&out)["error"];
    assert_eq!(error["kind"], "error");
    assert_eq!(error["path"], path);
    assert_eq!(error["os_error"], expected.raw_os_error().unwrap());
}

#[test]
fn find_and_show() {
    let found = json(&fluxome(&["--json", "find", MODEL, "glucose"]));
    let ids: Vec<&str> = found["matches"].as_array().unwrap().iter().map(|m| m["id"].as_str().unwrap()).collect();
    assert!(ids.contains(&"EX_glc__D_e") && ids.contains(&"glc__D_e"), "{ids:?}");
    // an exact id comes first
    assert_eq!(json(&fluxome(&["--json", "find", MODEL, "pfk"]))["matches"][0]["id"], "PFK");

    let out = fluxome(&["--json", "show", MODEL, "PFK,atp_c", "b1779"]);
    let items = json(&out)["items"].clone();
    assert_eq!(items[0]["equation"], "atp_c + f6p_c -> adp_c + fdp_c + h_c");
    assert_eq!(items[0]["gene_rule"], "b3916 or b1723");
    assert_eq!(items[1]["kind"], "metabolite");
    assert!(items[1]["reactions"].as_array().unwrap().iter().any(|r| r == "ATPM"));
    assert_eq!(items[2]["reactions"], serde_json::json!(["GAPD"]));
}

#[test]
fn errors_say_what_went_wrong_in_json() {
    let out = fluxome(&["--json", "fba", MODEL, "--objective", "PKF"]);
    assert_eq!(out.status.code(), Some(1));
    let e = &json(&out)["error"];
    assert_eq!((e["kind"].as_str(), e["id"].as_str(), e["suggestion"].as_str()), (Some("not_found"), Some("PKF"), Some("PFK")));
    assert!(String::from_utf8_lossy(&out.stderr).contains("did you mean \"PFK\"?"));

    // no optimum is an answer, not a failure: its own exit code
    let out = fluxome(&["--json", "fba", MODEL, "--bounds", "ATPM=500:500"]);
    assert_eq!(out.status.code(), Some(3));
    assert_eq!(json(&out)["error"]["kind"], "infeasible");
    assert_eq!(fluxome(&["fba", MODEL, "--bounds", "ATPM=500:500"]).status.code(), Some(3));

    let out = fluxome(&["--json", "fba", MODEL, "--nope"]);
    assert_eq!(out.status.code(), Some(2));
    assert_eq!(json(&out)["error"]["kind"], "usage");

    let out = fluxome(&["--json", "fba", MODEL, "--knockout", "b177"]);
    assert_eq!(json(&out)["error"]["suggestion"], "b1773");
}

/// The values the shell would offer after `args`, the last being the word
/// typed so far.
fn complete(args: &[&str]) -> Vec<String> {
    let out =
        Command::new(env!("CARGO_BIN_EXE_fluxome")).env("COMPLETE", "fish").args(["--", "fluxome"]).args(args).output().unwrap();
    String::from_utf8(out.stdout).unwrap().lines().map(|l| l.split('\t').next().unwrap().to_string()).collect()
}

#[test]
fn tab_completes_the_models_ids() {
    let ids = complete(&["fba", MODEL, "--knockout", "b17"]);
    assert!(ids.contains(&"b1779".to_string()) && ids.iter().all(|x| x.starts_with("b17")), "{ids:?}");
    assert!(complete(&["fba", MODEL, "--knockout", "PFL,b17"]).contains(&"PFL,b1779".to_string()));
    assert_eq!(complete(&["fba", MODEL, "--bounds", "EX_o2"]), ["EX_o2_e="]);
    assert_eq!(complete(&["fba", MODEL, "--objective", "ATPM=1,EX_o2"]), ["ATPM=1,EX_o2_e"]);
    assert_eq!(complete(&["envelope", MODEL, "EX_ac"]), ["EX_ac_e", "EX_acald_e"]);
    assert!(complete(&["show", MODEL, "atp"]).contains(&"atp_c".to_string()));
    assert_eq!(complete(&["fi"]), ["find"]);
    // without a model on the line there is nothing to offer
    assert!(complete(&["fba", "nope.xml", "--knockout", "b"]).is_empty());
}

#[test]
fn tsv_preserves_tabs_quotes_and_line_breaks() {
    let path = std::env::temp_dir().join(format!("fluxome-tsv-{}.json", std::process::id()));
    let name = "one\t\"two\"\r\nthree";
    let model = serde_json::json!({"reactions": [], "metabolites": [{"id": "demo", "name": name}]});
    std::fs::write(&path, model.to_string()).unwrap();
    let path = path.to_str().unwrap();
    let explicit = fluxome(&["--tsv", "find", path, "demo"]);
    let piped = fluxome(&["find", path, "demo"]);
    std::fs::remove_file(path).unwrap();
    assert!(explicit.status.success() && piped.status.success());
    assert_eq!(explicit.stdout, piped.stdout);
    let mut reader = csv::ReaderBuilder::new().delimiter(b'\t').from_reader(&explicit.stdout[..]);
    assert_eq!(reader.headers().unwrap(), &["kind", "id", "name", "equation"][..]);
    let mut rows = reader.records();
    assert_eq!(rows.next().unwrap().unwrap(), ["metabolite", "demo", name, ""][..]);
    assert!(rows.next().is_none());
}

#[test]
fn show_preserves_repeated_ids_and_membership_order() {
    let out = fluxome(&["--json", "show", MODEL, "atp_c,b1779,PFK,atp_c"]);
    assert!(out.status.success());
    let items = &json(&out)["items"];
    assert_eq!(items[0], items[3]);
    assert_eq!(items[1]["reactions"], serde_json::json!(["GAPD"]));
    assert!(items[2].get("reactions").is_none());
    let single = fluxome(&["--json", "show", MODEL, "atp_c"]);
    assert_eq!(items[0], json(&single)["items"][0]);
}
