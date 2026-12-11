//! Loop removal (CycleFreeFlux) on a toy cycle and on e_coli_core.

use std::path::Path;

use fluxome::Model;

#[test]
fn removes_a_planted_cycle() {
    let mut m = Model::default();
    m.reaction("EX_a", "-> a").unwrap().bounds(0.0..=10.0);
    m.reaction("L1", "a -> b").unwrap();
    m.reaction("L2", "b -> c").unwrap();
    m.reaction("L3", "c -> a").unwrap();
    m.reaction("OUT", "b ->").unwrap().objective(1.0);
    // an optimal solution that also runs the cycle at full speed
    let mut p = m.problem();
    p.set_bounds("OUT", 10.0).unwrap();
    p.maximize("L3").unwrap();
    let looped = p.solve().unwrap();
    assert_eq!(looped["L3"], 990.0); // L1 also carries the uptake
    let clean = m.remove_loops(&looped).unwrap();
    assert_eq!((clean["L1"], clean["L2"], clean["L3"], clean["OUT"]), (10.0, 0.0, 0.0, 10.0));
}

#[test]
fn ecoli_keeps_exchanges_and_growth() {
    let m = fluxome::read(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/e_coli_core.json")).unwrap();
    // FRD7 and SUCDi form a cycle (succinate <-> fumarate over quinones):
    // run it as fast as the optimum allows
    let mut p = m.problem();
    let z = p.optimize().unwrap();
    p.set_bounds("BIOMASS_Ecoli_core_w_GAM", z).unwrap();
    p.maximize("FRD7").unwrap();
    let mut looped = p.solve().unwrap();
    looped.objective = z;
    assert!(looped["FRD7"] > 900.0);
    let clean = m.remove_loops(&looped).unwrap();
    assert!(clean["FRD7"].abs() < 1e-6, "{}", clean["FRD7"]);
    for (j, r) in m.reactions().iter().enumerate() {
        if r.is_boundary() {
            assert!((clean[j] - looped[j]).abs() < 1e-6, "{} changed", r.id);
        }
        assert!(clean[j].abs() <= looped[j].abs() + 1e-6 && clean[j] * looped[j] >= -1e-9, "{} grew or flipped", r.id);
    }
    assert!((clean["BIOMASS_Ecoli_core_w_GAM"] - z).abs() < 1e-6);
    assert!(clean.total_flux() < looped.total_flux() - 1000.0);
}

#[test]
fn summary_of_ecoli() {
    let m = fluxome::read(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/e_coli_core.json")).unwrap();
    let s = m.summary(&m.pfba().run().unwrap());
    let uptake: Vec<&str> = s.uptake.iter().map(|e| e.metabolite.as_str()).collect();
    assert_eq!(uptake, ["o2_e", "glc__D_e", "nh4_e", "pi_e"]);
    let glc = &s.uptake[1];
    assert_eq!((glc.rate, glc.carbons, glc.carbon_share), (10.0, Some(6.0), Some(1.0)));
    let secreted: Vec<&str> = s.secretion.iter().map(|e| e.metabolite.as_str()).collect();
    assert_eq!(secreted, ["h2o_e", "co2_e", "h_e"]);
    assert!(s.to_string().contains("glc__D_e"));
}

#[test]
fn loopless_fva_matches_cobrapy() {
    let m = fluxome::read(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/e_coli_core.json")).unwrap();
    // cobrapy's flux_variability_analysis(loopless=True): only the
    // succinate/fumarate cycle differs from plain FVA. cobrapy gives FRD7 a
    // maximum of 0 at fractions 0.9 and 0, but its fallback is a heuristic:
    // with SUCDi blocked (no cycle possible) FRD7 reaches 0.5129 at 90%
    // growth and 15.04 without a growth requirement, which the exact MILP
    // finds.
    for (fraction, sucdi, frd7) in
        [(1.0, (5.064376, 5.064376), (0.0, 0.0)), (0.9, (0.0, 8.045934), (0.0, 0.5129142)), (0.0, (0.0, 20.0), (0.0, 15.0411429))]
    {
        let plain = m.fva().fraction(fraction).run().unwrap();
        let ll = m.fva().fraction(fraction).loopless().run().unwrap();
        let close = |a: f64, b: f64| (a - b).abs() < 1e-5;
        for ((id, lo, hi), (_, plo, phi)) in ll.iter().zip(plain.iter()) {
            let (elo, ehi) = match id {
                "SUCDi" => sucdi,
                "FRD7" => frd7,
                _ => (plo, phi),
            };
            assert!(close(lo, elo) && close(hi, ehi), "fraction {fraction}: {id} {lo}..{hi}, expected {elo}..{ehi}");
        }
    }
}

#[test]
fn loopless_fva_of_a_pure_cycle() {
    let mut m = Model::default();
    m.reaction("EX_a", "-> a").unwrap().bounds(0.0..=10.0);
    m.reaction("L1", "a -> b").unwrap();
    m.reaction("L2", "b -> c").unwrap();
    m.reaction("L3", "c -> a").unwrap();
    m.reaction("OUT", "b ->").unwrap().objective(1.0);
    let r = m.fva().loopless().run().unwrap();
    let (lo, hi) = r["L3"];
    assert!(lo.abs() < 1e-9 && hi.abs() < 1e-9, "{lo}..{hi}");
    let (lo, hi) = r["L1"];
    assert!((lo - 10.0).abs() < 1e-6 && (hi - 10.0).abs() < 1e-6, "{lo}..{hi}");
    let (_, hi) = m.fva().run().unwrap()["L3"];
    assert!((hi - 990.0).abs() < 1e-6);
}

#[test]
fn geometric_fba_is_central_and_matches_cobrapy_off_the_cycle() {
    let m = fluxome::read(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/e_coli_core.json")).unwrap();
    let g = m.geometric_fba().run().unwrap();
    // cobrapy's geometric_fba, except on the SUCDi/FRD7 cycle, where its
    // constraints use the FVA minimum instead of the center
    for (id, v) in [
        ("PGI", 4.860861),
        ("PPC", 2.504309),
        ("G6PDH2r", 4.959985),
        ("GLUDy", -4.541857),
        ("PDH", 9.282533),
        ("ME1", 0.0),
        ("PFL", 0.0),
    ] {
        assert!((g[id] - v).abs() < 1e-4, "{id}: {} vs {v}", g[id]);
    }
    assert!((g.objective - 0.8739215).abs() < 1e-6);
    // the cycle sits at the center of its range
    let fva = m.fva().run().unwrap();
    for id in ["SUCDi", "FRD7"] {
        let (lo, hi) = fva[id];
        assert!((g[id] - 0.5 * (lo + hi)).abs() < 1e-3, "{id}: {} vs center {}", g[id], 0.5 * (lo + hi));
    }
}
