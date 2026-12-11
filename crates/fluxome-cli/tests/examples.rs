//! Every example in `--help` runs, on e_coli_core.

use std::path::Path;
use std::process::Command;

const MODEL: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../fluxome/tests/data/e_coli_core.xml");

fn fluxome(dir: &Path, args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_fluxome")).current_dir(dir).args(args).output().unwrap()
}

/// The example command lines of `fluxome [COMMAND] --help`.
fn examples(dir: &Path, command: Option<&str>) -> Vec<String> {
    let out = fluxome(dir, &command.into_iter().chain(["--help"]).collect::<Vec<_>>());
    let help = String::from_utf8(out.stdout).unwrap();
    let Some((_, examples)) = help.split_once("Examples:\n") else { return Vec::new() };
    examples
        .lines()
        .map_while(|l| l.strip_prefix("  fluxome "))
        .map(|l| l.split(" #").next().unwrap().trim().to_string())
        .collect()
}

#[test]
fn every_help_example_runs() {
    let dir = std::env::temp_dir().join(format!("fluxome-examples-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::copy(MODEL, dir.join("e_coli_core.xml")).unwrap();
    std::fs::copy(MODEL, dir.join("universal.xml")).unwrap();
    std::fs::write(dir.join("core.txt"), "PGI\nPFK\nBIOMASS_Ecoli_core_w_GAM\n").unwrap();
    // a value for every gene of the model
    let found = fluxome(&dir, &["--json", "find", "e_coli_core.xml", "b"]);
    let found: serde_json::Value = serde_json::from_slice(&found.stdout).unwrap();
    let genes: Vec<&str> =
        found["matches"].as_array().unwrap().iter().filter(|m| m["kind"] == "gene").map(|m| m["id"].as_str().unwrap()).collect();
    assert!(genes.len() > 100);
    let table: String = genes.iter().enumerate().map(|(k, g)| format!("{g}\t{}\n", 1 + k % 10)).collect();
    std::fs::write(dir.join("expression.tsv"), table).unwrap();

    let main = String::from_utf8(fluxome(&dir, &["--help"]).stdout).unwrap();
    let commands: Vec<&str> = main
        .split_once("Commands:\n")
        .unwrap()
        .1
        .lines()
        .map_while(|l| l.strip_prefix("  "))
        .filter_map(|l| l.split_whitespace().next())
        .filter(|c| *c != "help")
        .collect();
    assert!(commands.len() > 20, "{commands:?}");
    let mut ran = examples(&dir, None).len();
    for c in &commands {
        let lines = examples(&dir, Some(c));
        assert!(!lines.is_empty(), "`fluxome {c} --help` has no examples");
        ran += lines.len();
        for line in lines.iter().chain(examples(&dir, None).iter().filter(|l| l.starts_with(c))) {
            let args: Vec<&str> = line.split_whitespace().collect();
            let out = fluxome(&dir, &args);
            assert!(out.status.success(), "fluxome {line}\n{}", String::from_utf8_lossy(&out.stderr));
        }
    }
    assert!(ran > 40, "{ran}");
    std::fs::remove_dir_all(&dir).unwrap();
}
