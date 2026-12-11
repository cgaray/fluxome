//! Gap-filling e_coli_core after removing lower glycolysis.

use std::path::Path;

use fluxome::Model;

fn ecoli() -> Model {
    fluxome::read(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/e_coli_core.json")).unwrap()
}

#[test]
fn refills_lower_glycolysis() {
    let full = ecoli();
    let mut draft = full.clone();
    // without enolase and phosphoglycerate mutase, glucose can't reach pyruvate
    draft.remove_reactions(["ENO", "PGM"]).unwrap();
    assert_eq!(draft.num_reactions(), full.num_reactions() - 2);
    assert!(draft.fba().map_or(0.0, |s| s.objective) < 0.1);
    // the database: the two removed reactions, a one-step bypass and a decoy
    let mut universal = Model::default();
    for id in ["ENO", "PGM"] {
        universal.reaction(id, &full.equation(id).unwrap()).unwrap();
    }
    universal.reaction("BYPASS", "3pg_c -> pep_c + h2o_c").unwrap();
    universal.reaction("DECOY", "pyr_c -> lac__D_c").unwrap();
    let fills = draft.gapfill(&universal).growth(0.5).alternatives(3).run().unwrap();
    assert_eq!(fills, [vec!["BYPASS"], vec!["ENO", "PGM"]]);
    // the first fill restores growth
    let mut fixed = draft.clone();
    fixed.reaction("BYPASS", "3pg_c -> pep_c + h2o_c").unwrap();
    assert!(fixed.fba().unwrap().objective > 0.5);
}

#[test]
fn remove_reactions_keeps_constraints_consistent() {
    let mut m = ecoli();
    m.constrain("pool", [("PGK", -1.0), ("PYK", 1.0)], ..=12.0).unwrap();
    m.remove_reactions(["PGK"]).unwrap();
    let c = &m.constraints()[0];
    assert_eq!(c.reactions.len(), 1);
    assert_eq!(m.reactions()[c.reactions[0].0].id, "PYK");
    assert!(m.require_reaction("PGK").is_err());
    assert_eq!(m.reactions()[m.require_reaction("PYK").unwrap()].id, "PYK");
}

#[test]
fn remove_constraints_keeps_ids_consistent() {
    let mut m = ecoli();
    m.constrain("a", [("PGK", -1.0), ("PYK", 1.0)], ..=12.0).unwrap();
    m.constrain("b", [("PGI", 1.0)], ..=4.0).unwrap();
    m.remove_constraints(["a"]).unwrap();
    assert_eq!(m.constraints().len(), 1);
    assert_eq!(m.require_constraint("b").unwrap(), 0);
    assert!(m.require_constraint("a").is_err());
    let capped = m.fba().unwrap();
    assert!(capped.dual("b").is_ok());
    m.remove_constraints(0..m.constraints().len()).unwrap();
    assert!(m.fba().unwrap().objective > capped.objective);
}
