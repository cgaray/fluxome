//! OptKnock on e_coli_core, checked against brute force over knockouts.

use std::path::Path;

use fluxome::Model;

fn ecoli() -> Model {
    fluxome::read(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/e_coli_core.json")).unwrap()
}

/// The most `target` at maximal growth of the mutant, if it keeps growth.
fn optimistic(m: &Model, knockouts: &[&str], target: &str, min_growth: f64) -> Option<f64> {
    let mutant = m.without_reactions(knockouts.iter().copied()).unwrap();
    let mut p = mutant.problem();
    let growth = p.optimize().ok()?;
    if growth < min_growth {
        return None;
    }
    let objective = p.objective();
    p.add_row(&objective, growth - 1e-9..);
    p.maximize(target).unwrap();
    p.optimize().ok()
}

#[test]
fn optknock_matches_brute_force() {
    let m = ecoli();
    let target = "EX_succ_e";
    let candidates =
        ["ACKr", "PTAr", "PFL", "LDH_D", "ALCD2x", "ACALD", "PDH", "ME2", "PPC", "FUM", "MDH", "SUCDi", "ICL", "MALS", "PYK"];
    for k in [1, 2] {
        let design = m.optknock(target).candidates(candidates).max_knockouts(k).min_growth(0.1).run().unwrap();
        let mut best = optimistic(&m, &[], target, 0.1).unwrap();
        for (a, x) in candidates.iter().enumerate() {
            if let Some(z) = optimistic(&m, &[x], target, 0.1) {
                best = best.max(z);
            }
            if k == 2 {
                for y in &candidates[a + 1..] {
                    if let Some(z) = optimistic(&m, &[x, y], target, 0.1) {
                        best = best.max(z);
                    }
                }
            }
        }
        assert!((design.production - best).abs() < 1e-4, "k = {k}: OptKnock {design:?}, brute force {best}");
        assert!(design.knockouts.len() <= k && design.growth >= 0.1 - 1e-6);
        assert!(design.guaranteed <= design.production + 1e-9);
    }
}
