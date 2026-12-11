//! Expression data, E-Flux, GIMME and iMAT: hand-checkable toy networks,
//! e_coli_core with synthetic expression, and eflux-rs's toy example.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use fluxome::{Expression, Model, Normalize};

fn data(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(name)
}

fn ecoli() -> Model {
    fluxome::read(data("e_coli_core.json")).unwrap()
}

/// Two routes from A to P, each of two steps with capacity 10:
/// `a1: A -> B (g1)`, `a2: B -> P (g2)` and `b1: A -> C (g3)`,
/// `b2: C -> P (g4 and g5)`. Uptake is free; export of P is maximized.
fn two_routes() -> Model {
    let mut m = Model::new("two_routes");
    m.reaction("uptake", "-> A").unwrap();
    m.reaction("a1", "A -> B").unwrap().upper(10.0).rule("g1").unwrap();
    m.reaction("a2", "B -> P").unwrap().upper(10.0).rule("g2").unwrap();
    m.reaction("b1", "A -> C").unwrap().upper(10.0).rule("g3").unwrap();
    m.reaction("b2", "C -> P").unwrap().upper(10.0).rule("g4 and g5").unwrap();
    m.reaction("export", "P ->").unwrap();
    m.maximize("export").unwrap();
    m
}

/// Route a expressed at `a`, route b at `b`.
fn routes(a: f64, b: f64) -> Expression {
    Expression::new([("g1", a), ("g2", a), ("g3", b), ("g4", b), ("g5", 2.0 * b)])
}

/// Deterministic pseudo-random expression for every gene of `m`, in [1, 100].
fn synthetic(m: &Model) -> Expression {
    m.genes().iter().enumerate().map(|(i, g)| (g.id.clone(), 1.0 + ((i * 7919 + 13) % 100) as f64)).collect()
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-6 * a.abs().max(b.abs()).max(1.0)
}

#[test]
fn expression_from_pairs_maps_and_files() {
    let m = two_routes();
    let e = Expression::new([("g1", 4.0), ("g4", 2.0), ("g5", 3.0), ("nope", 1.0)]);
    let from_map: Expression =
        HashMap::from([("g1".to_string(), 4.0), ("g4".into(), 2.0), ("g5".into(), 3.0), ("nope".into(), 1.0)]).into();
    assert_eq!(e, from_map);
    let c = e.coverage(&m);
    assert_eq!(c.matched, 3);
    assert_eq!(c.unknown, ["nope"]);
    assert_eq!(c.missing, ["g2", "g3"]);
    // a1 = g1, a2 and b1 have no data, b2 = min(g4, g5)
    let v = e.reaction_values(&m, f64::min, |a, b| a + b);
    assert_eq!(v, [None, Some(4.0), None, None, Some(2.0), None]);
    assert_eq!(e.reaction_values(&m, f64::max, f64::max)[4], Some(3.0));
    // an `and` with a missing gene uses the genes that have data
    let partial = Expression::new([("g5", 7.0)]);
    assert_eq!(partial.reaction_values(&m, f64::min, f64::max)[4], Some(7.0));

    let file = Expression::read(data("eflux_toy_control.tsv")).unwrap();
    assert_eq!(file.len(), 5);
    assert_eq!(file.get("g4"), Some(80.0));
}

#[test]
fn eflux_on_two_routes() {
    let m = two_routes();
    // route a at 100 keeps its capacity, route b at 20 gets a fifth: 10 + 2
    let sol = m.eflux(&routes(100.0, 20.0)).run().unwrap();
    assert!(close(sol.objective, 12.0), "{}", sol.objective);
    assert!(close(sol["a2"], 10.0) && close(sol["b2"], 2.0));
    // the other way round
    let sol = m.eflux(&routes(20.0, 100.0)).pfba(true).run().unwrap();
    assert!(close(sol.objective, 12.0));
    assert!(close(sol["a1"], 2.0) && close(sol["b1"], 10.0));
    // an unexpressed route is blocked; a route without data is untouched
    let sol = m.eflux(&Expression::new([("g1", 0.0), ("g3", 5.0)])).run().unwrap();
    assert!(close(sol.objective, 10.0) && close(sol["a1"], 0.0));
    let sol = m.eflux(&Expression::new([("g1", 1.0), ("g3", 5.0)])).run().unwrap();
    assert!(close(sol.objective, 12.0));
    // data matching no gene is an error, not plain FBA (#9)
    for normalize in [Normalize::Max, Normalize::Quantile(0.5), Normalize::Value(1.0)] {
        let e = m.eflux(&Expression::new([("nope", 1.0)])).normalize(normalize).run().unwrap_err();
        assert!(e.to_string().contains("no reaction has expression data"), "{e}");
    }
    // a normalizer below the maximum caps scales at 1
    let e = routes(100.0, 20.0);
    let scales = m.eflux(&e).normalize(Normalize::Value(40.0)).scales().unwrap();
    assert_eq!(scales, [None, Some(1.0), Some(1.0), Some(0.5), Some(0.5), None]);
    let scales = m.eflux(&e).normalize(Normalize::Quantile(0.0)).scales().unwrap();
    assert_eq!(scales[1], Some(1.0));
    // the bounds are those of the constrained model
    let constrained = m.eflux(&e).model().unwrap();
    assert_eq!(constrained.reactions()[3].upper_bound, 2.0);
    // negative (log-scale) data is an error
    assert!(m.eflux(&Expression::new([("g1", -1.0)])).run().is_err());
}

#[test]
fn gimme_on_two_routes() {
    let m = two_routes();
    // half the optimum (20) fits through route a alone, at no cost
    let r = m.gimme(&routes(100.0, 10.0)).threshold(50.0).fraction(0.5).run().unwrap();
    assert!(close(r.inconsistency, 0.0));
    assert!(close(r["b1"], 0.0) && close(r["a2"], 10.0));
    assert!(r.used_below.is_empty());
    let r = m.gimme(&routes(10.0, 100.0)).threshold(50.0).fraction(0.5).run().unwrap();
    assert!(close(r["a1"], 0.0) && close(r["b2"], 10.0));
    // the full optimum needs route b: 10 flux through two reactions 40 below
    let r = m.gimme(&routes(100.0, 10.0)).threshold(50.0).fraction(1.0).run().unwrap();
    assert!(close(r.solution.objective, 20.0));
    assert!(close(r.inconsistency, 800.0), "{}", r.inconsistency);
    assert_eq!(r.used_below.len(), 2);
}

#[test]
fn imat_on_two_routes() {
    let m = two_routes();
    let r = m.imat(&routes(100.0, 10.0)).low(20.0).high(50.0).epsilon(1.0).run().unwrap();
    assert_eq!(r.high, ["a1", "a2"]);
    assert_eq!(r.low, ["b1", "b2"]);
    assert_eq!(r.active, ["a1", "a2"]);
    assert_eq!(r.inactive, ["b1", "b2"]);
    assert_eq!(r.score(), 4);
    assert!(r["a1"] >= 1.0 - 1e-6 && r["b1"].abs() < 1e-9);
    let r = m.imat(&routes(10.0, 100.0)).low(20.0).high(50.0).run().unwrap();
    assert_eq!(r.active, ["b1", "b2"]);
    assert!(r["b2"] >= 1.0 - 1e-6 && r["a2"].abs() < 1e-9);
    // a route can't be both on (b1 high) and off (b2 low): one call is lost
    let e = Expression::new([("g1", 10.0), ("g2", 10.0), ("g3", 100.0), ("g4", 1.0), ("g5", 1.0)]);
    let r = m.imat(&e).low(20.0).high(50.0).run().unwrap();
    assert_eq!(r.score(), 3);
    assert!(m.imat(&e).low(50.0).high(20.0).run().is_err());
}

#[test]
fn eflux_on_e_coli_core() {
    let m = ecoli();
    let fba = m.fba().unwrap().objective;
    let e = synthetic(&m);
    let eflux = m.eflux(&e);
    let scales = eflux.scales().unwrap();
    // the most expressed reaction keeps its bounds
    let max = scales.iter().flatten().fold(0.0f64, |a, &b| a.max(b));
    assert_eq!(max, 1.0);
    let constrained = eflux.model().unwrap();
    let sol = eflux.run().unwrap();
    assert!(sol.objective > 0.0 && sol.objective <= fba + 1e-9, "{} vs {fba}", sol.objective);
    for (j, r) in constrained.reactions().iter().enumerate() {
        assert!(sol[j] >= r.lower_bound - 1e-6 && sol[j] <= r.upper_bound + 1e-6, "{}", r.id);
    }
    let p = m.eflux(&e).pfba(true).run().unwrap();
    assert!(close(p.objective, sol.objective));
    assert!(p.total_flux() <= sol.total_flux() + 1e-6);
    // uniform data with or = max scales nothing: plain FBA
    let ones: Expression = m.genes().iter().map(|g| (g.id.clone(), 1.0)).collect();
    let flat = m.eflux(&ones).rules(f64::min, f64::max).run().unwrap();
    assert!(close(flat.objective, fba));
}

#[test]
fn gimme_on_e_coli_core() {
    let m = ecoli();
    let fba = m.fba().unwrap().objective;
    let e = synthetic(&m);
    // a threshold of 0 penalizes nothing: FBA's optimum
    let r = m.gimme(&e).threshold(0.0).fraction(1.0).run().unwrap();
    assert!(close(r.solution.objective, fba), "{} vs {fba}", r.solution.objective);
    assert_eq!(r.inconsistency, 0.0);
    // the default threshold is the median reaction value
    let r9 = m.gimme(&e).run().unwrap();
    assert!(r9.threshold > 1.0 && r9.inconsistency > 0.0);
    assert!(r9.solution.objective >= 0.9 * fba - 1e-6);
    // a higher fraction needs at least as much low-expression flux
    let r1 = m.gimme(&e).threshold(r9.threshold).fraction(1.0).run().unwrap();
    assert!(r1.inconsistency >= r9.inconsistency - 1e-6);
    // the score is what it says
    let values = e.reaction_values(&m, f64::min, |a, b| a + b);
    let score: f64 = values
        .iter()
        .enumerate()
        .filter_map(|(j, x)| x.filter(|&x| x < r9.threshold).map(|x| (r9.threshold - x) * r9[j].abs()))
        .sum();
    assert!(close(score, r9.inconsistency), "{score} vs {}", r9.inconsistency);
}

#[test]
fn imat_on_e_coli_core() {
    let m = ecoli();
    let e = synthetic(&m);
    let eps = 1.0;
    let r = m.imat(&e).epsilon(eps).run().unwrap();
    assert!(!r.high.is_empty() && !r.low.is_empty());
    let flux = |id: &str| r.solution.flux(id).unwrap().abs();
    // the binary decisions agree with the fluxes, both ways (at the optimum
    // a reaction that complies is counted)
    for id in &r.high {
        assert_eq!(r.active.contains(id), flux(id) >= eps - 1e-6, "{id}: {}", flux(id));
    }
    for id in &r.low {
        assert_eq!(r.inactive.contains(id), flux(id) <= 1e-6, "{id}: {}", flux(id));
    }
    // steady state
    let rows = m.stoichiometry_rows();
    for row in rows {
        let balance: f64 = row.iter().map(|&(j, c)| c * r[j]).sum();
        assert!(balance.abs() < 1e-6);
    }
    assert!(r.score() > r.high.len().max(r.low.len()));
}

/// eflux-rs's `examples/toy` (A -> B -> C -> P with R1 = g1, R2 = g2 or g3,
/// R3 = g4 and g5): its E-Flux gives production 0.8 for the control and 0.2
/// for drug A, under uniform bounds of 1. fluxome scales the model's own
/// bounds (1000), so the same optimum times 1000, and the same log ratio -2.
#[test]
fn eflux_matches_eflux_rs_toy() {
    let m = fluxome::read(data("eflux_toy.json")).unwrap();
    let control = Expression::read(data("eflux_toy_control.tsv")).unwrap();
    let drug = Expression::read(data("eflux_toy_drugA.tsv")).unwrap();
    let scales = m.eflux(&control).scales().unwrap();
    // eflux-rs's bounds: [1, 1, 1, 0.8, 1], exchanges and rule-less reactions at 1
    assert_eq!(scales, [None, Some(1.0), Some(1.0), Some(0.8), None]);
    let c = m.eflux(&control).run().unwrap().objective;
    let d = m.eflux(&drug).run().unwrap().objective;
    assert!(close(c, 800.0) && close(d, 200.0), "{c} {d}");
    assert!(close((d / c).log2(), -2.0));
}
