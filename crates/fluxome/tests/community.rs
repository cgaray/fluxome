//! SteadyCom on two-member communities.

use std::path::Path;

use fluxome::{Community, Model};

fn ecoli() -> Model {
    fluxome::read(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/e_coli_core.json")).unwrap()
}

#[test]
fn two_copies_grow_like_one() {
    let m = ecoli();
    let c = Community::new([("a", &m), ("b", &m)]).unwrap();
    let r = c.steadycom().run().unwrap();
    assert!((r.growth - 0.8739215).abs() < 1e-5, "{}", r.growth);
    let total: f64 = r.abundances.iter().map(|a| a.1).sum();
    assert!((total - 1.0).abs() < 1e-6);
}

/// A member whose metabolites live in compartments `c` and `e`.
fn member(reactions: &[(&str, &str)], biomass: &str) -> Model {
    let mut m = Model::new("member");
    for (id, eq) in reactions {
        m.reaction(id, eq).unwrap();
    }
    for met in m.metabolites_mut().iter_mut() {
        met.compartment = if met.id.ends_with("_e") { "e".into() } else { "c".into() };
    }
    m.maximize(biomass).unwrap();
    m
}

#[test]
fn obligate_cross_feeding() {
    // A eats s and makes a, but needs b to grow; B lives on a and makes b
    let a = member(
        &[
            ("EX_s_e", "s_e <=>"),
            ("EX_a_e", "a_e <=>"),
            ("EX_b_e", "b_e <=>"),
            ("S_UP", "s_e -> s_c"),
            ("MAKE_A", "s_c -> a_c"),
            ("A_OUT", "a_c -> a_e"),
            ("B_IN", "b_e -> b_c"),
            ("GROW", "s_c + 0.1 b_c ->"),
        ],
        "GROW",
    );
    let b = member(
        &[
            ("EX_a_e", "a_e <=>"),
            ("EX_b_e", "b_e <=>"),
            ("A_IN", "a_e -> a_c"),
            ("MAKE_B", "a_c -> b_c"),
            ("B_OUT", "b_c -> b_e"),
            ("GROW", "a_c ->"),
        ],
        "GROW",
    );
    let mut c = Community::new([("A", &a), ("B", &b)]).unwrap();
    // only s in the medium, at most 10
    for r in c.model_mut().reactions_mut().iter_mut() {
        match r.id.as_str() {
            "EX_s_e" => (r.lower_bound, r.upper_bound) = (-10.0, 0.0),
            "EX_a_e" | "EX_b_e" => (r.lower_bound, r.upper_bound) = (0.0, 1000.0),
            _ => {}
        }
    }
    // alone, neither grows
    for (name, m) in [("A", &a), ("B", &b)] {
        let mut alone = m.clone();
        for r in alone.reactions_mut().iter_mut() {
            if r.id == "EX_b_e" || r.id == "EX_a_e" {
                (r.lower_bound, r.upper_bound) = (0.0, 1000.0);
            }
            if r.id == "EX_s_e" {
                (r.lower_bound, r.upper_bound) = (-10.0, 0.0);
            }
        }
        assert!(alone.fba().map_or(0.0, |s| s.objective) < 1e-9, "{name} grows alone");
    }
    let r = c.steadycom().run().unwrap();
    // analytically: A's uptake of s feeds its growth and all the a, so
    // s = mu (X_A + X_B + 0.1 X_A) = mu (1 + 0.1 X_A) <= 10, and it is one of
    // A's reactions, so also <= 1000 X_A. Hence X_A >= 0.01 and
    // mu = 10 / 1.001.
    assert!((r.growth - 10.0 / 1.001).abs() < 1e-5, "{}", r.growth);
    let x: Vec<f64> = r.abundances.iter().map(|a| a.1).collect();
    assert!((x[0] - 0.01).abs() < 1e-5 && (x[0] + x[1] - 1.0).abs() < 1e-6, "{x:?}");
    // steady state of the joint model holds for the community fluxes
    let m = c.model();
    for row in m.stoichiometry_rows() {
        let s: f64 = row.iter().map(|&(j, a)| a * r.fluxes[j]).sum();
        assert!(s.abs() < 1e-6);
    }
}
