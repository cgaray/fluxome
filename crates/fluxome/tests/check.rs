//! Model quality checks on e_coli_core (reference values from memote) and
//! on toy models with planted errors.

use std::path::Path;

use fluxome::{Metabolite, Model, Verdict};

fn ecoli() -> Model {
    fluxome::read(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/e_coli_core.json")).unwrap()
}

#[test]
fn ecoli_core() {
    let report = ecoli().check().run().unwrap();
    for id in ["mass_balance", "charge_balance", "stoichiometric_consistency", "energy_cycles", "growth", "formulas"] {
        assert_eq!(report[id].verdict(), Verdict::Pass, "{id}: {}", report[id].summary);
    }
    // e_coli_core's biomass weighs 1.54 g/mmol, and the core network can't
    // make nucleotides or cofactors from scratch
    assert_eq!(report["biomass_weight"].verdict(), Verdict::Fail);
    let blocked = &report["biomass_precursors"].items;
    assert!(blocked.contains(&"atp_c".to_string()) && blocked.contains(&"nad_c".to_string()), "{blocked:?}");
    assert_eq!(report["blocked_reactions"].items.len(), 8);
    assert_eq!(report["duplicates"].items, ["SUCDi = FRD7"]);
    assert!(report.score() > 0.85 && report.score() < 0.95, "{}", report.score());
}

#[test]
fn quick_checks_skip_lps() {
    let report = ecoli().check().flux(false).run().unwrap();
    assert!(report.get("energy_cycles").is_none() && report.get("mass_balance").is_some());
}

fn chemical(model: &mut Model, id: &str, formula: &str, charge: i32) {
    let metabolite = Metabolite {
        id: id.into(),
        compartment: "c".into(),
        formula: Some(formula.into()),
        charge: Some(charge),
        ..Default::default()
    };
    model.add_metabolite(metabolite).unwrap();
}

#[test]
fn finds_planted_errors() {
    let mut m = Model::default();
    for (id, formula, charge) in [
        ("atp_c", "C10H12N5O13P3", -4),
        ("adp_c", "C10H12N5O10P2", -3),
        ("pi_c", "HO4P", -2),
        ("h_c", "H", 1),
        ("h2o_c", "H2O", 0),
        ("a_c", "C2H4O2", 0),
        ("b_c", "C2H4O2", 0),
        ("x_c", "C3H6O3", -1),
    ] {
        chemical(&mut m, id, formula, charge);
    }
    m.reaction("EX_a", "a_c <=>").unwrap();
    m.reaction("AB", "a_c -> b_c").unwrap();
    m.reaction("AB2", "2 a_c -> 2 b_c").unwrap(); // a duplicate of AB
    // a balanced ATP synthase without a proton gradient: ATP from nothing
    m.reaction("MAGIC", "adp_c + pi_c + h_c -> atp_c + h2o_c").unwrap();
    m.reaction("ATPM", "atp_c + h2o_c -> adp_c + pi_c + h_c").unwrap();
    m.reaction("WATER", "<=> h2o_c").unwrap();
    m.reaction("DEAD", "b_c -> x_c").unwrap(); // x_c is only produced, and C2H4O2 -> C3H6O3 is unbalanced
    m.reaction("EX_b", "b_c ->").unwrap().objective(1.0);
    let report = m.check().run().unwrap();
    let ids = |id: &str| report[id].items.iter().map(|s| s.split(':').next().unwrap().to_string()).collect::<Vec<_>>();
    assert_eq!(ids("mass_balance"), ["DEAD"]);
    assert_eq!(ids("charge_balance"), ["DEAD"]);
    assert_eq!(report["energy_cycles"].items, ["ATP"]);
    assert_eq!(report["energy_cycles"].verdict(), Verdict::Fail);
    assert_eq!(report["duplicates"].items, ["AB = AB2", "MAGIC = ATPM"]);
    assert_eq!(ids("dead_ends"), ["x_c"]);
    // water only cycles between MAGIC and ATPM
    assert_eq!(report["blocked_reactions"].items, ["WATER", "DEAD"]);
}
