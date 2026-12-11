//! FASTCC and FASTCORE on e_coli_core.

use std::collections::BTreeSet;
use std::path::Path;

use fluxome::Model;

fn ecoli() -> Model {
    fluxome::read(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/e_coli_core.json")).unwrap()
}

#[test]
fn fastcc_agrees_with_fva() {
    let m = ecoli();
    let consistent: BTreeSet<String> = m.fastcc().run().unwrap().into_iter().collect();
    let fva = m.fva().fraction(0.0).run().unwrap();
    let carrying: BTreeSet<String> =
        fva.iter().filter(|(_, lo, hi)| lo.abs() > 1e-4 || hi.abs() > 1e-4).map(|(id, _, _)| id.to_string()).collect();
    assert_eq!(consistent, carrying);
    assert_eq!(consistent.len(), m.num_reactions() - 8);
}

#[test]
fn fastcore_builds_a_small_consistent_model_around_the_core() {
    let full = ecoli();
    // a consistent starting model
    let consistent = full.fastcc().run().unwrap();
    let mut m = full.clone();
    let drop: Vec<String> = full.reactions().iter().map(|r| r.id.clone()).filter(|id| !consistent.contains(id)).collect();
    m.remove_reactions(&drop).unwrap();
    let core = ["PGK", "PYK", "CS", "BIOMASS_Ecoli_core_w_GAM"];
    let kept = m.fastcore(core).run().unwrap();
    for c in core {
        assert!(kept.iter().any(|k| k == c), "{c} missing");
    }
    assert!(kept.len() < m.num_reactions(), "{} of {}", kept.len(), m.num_reactions());
    // the kept reactions form a consistent model on their own
    let mut small = m.clone();
    let others: Vec<String> = m.reactions().iter().map(|r| r.id.clone()).filter(|id| !kept.contains(id)).collect();
    small.remove_reactions(&others).unwrap();
    let mut a = small.fastcc().run().unwrap();
    let mut b = kept.clone();
    a.sort();
    b.sort();
    assert_eq!(a, b);
    assert!(small.fba().unwrap().objective > 0.1);
}

#[test]
fn fastcore_rejects_blocked_core() {
    let m = ecoli();
    // FRUpts2 can't carry flux without fructose in the medium
    assert!(m.fastcore(["FRUpts2"]).run().is_err());
}
