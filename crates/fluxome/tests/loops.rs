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
    for (j, r) in m.reactions.iter().enumerate() {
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
