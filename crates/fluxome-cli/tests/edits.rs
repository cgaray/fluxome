//! `--bounds` and `--knockout`, through the real binary.

use std::process::Command;

const MODEL: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../fluxome/tests/data/e_coli_core.xml");

/// The objective `fluxome fba MODEL ARGS --tsv` reports, or its error.
fn fba(args: &[&str]) -> Result<f64, String> {
    let out = Command::new(env!("CARGO_BIN_EXE_fluxome")).args(["--tsv", "fba", MODEL]).args(args).output().unwrap();
    if !out.status.success() {
        return Err(String::from_utf8_lossy(&out.stderr).into_owned());
    }
    let text = String::from_utf8(out.stdout).unwrap();
    let line = text.lines().next().unwrap();
    Ok(line.strip_prefix("# objective\t").unwrap().parse().unwrap())
}

fn close(x: Result<f64, String>, want: f64) {
    let x = x.unwrap();
    assert!((x - want).abs() < 1e-6, "{x} != {want}");
}

#[test]
fn bounds_and_knockouts_change_the_model() {
    close(fba(&[]), 0.8739215);
    // cobrapy: anaerobic growth, and with PFL knocked out too
    close(fba(&["--bounds", "EX_o2_e=0:1000"]), 0.2116629);
    close(fba(&["--bounds", "EX_o2_e=0:"]), 0.2116629);
    close(fba(&["--bounds", "EX_o2_e=0:", "--knockout", "PFL"]), 0.1799851);
    // gapA is essential
    close(fba(&["--knockout", "b1779"]), 0.0);
    // repeated flags and comma lists are the same
    let a = fba(&["--bounds", "EX_o2_e=0:,EX_glc__D_e=-5:"]).unwrap();
    let b = fba(&["--bounds", "EX_o2_e=0:", "--bounds", "EX_glc__D_e=-5:"]).unwrap();
    assert_eq!(a, b);
}

#[test]
fn bad_edits_are_errors() {
    for (args, says) in [
        (["--bounds", "EX_o2_e"], "expected REACTION=LO:HI"),
        (["--bounds", "EX_o2_e=5:1"], "no flux is"),
        (["--bounds", "EX_o2_e=inf:"], "no flux is"),
        (["--bounds", "EX_o2_e=nan:1"], "expected REACTION=LO:HI"),
        (["--bounds", "nope=0:1"], "nope"),
        (["--bounds", "EX_o2_e=0:1,EX_o2_e=0:2"], "twice"),
        (["--knockout", "nope"], "no gene or reaction"),
    ] {
        let e = fba(&args).unwrap_err();
        assert!(e.contains(says), "{args:?}: {e}");
    }
}
