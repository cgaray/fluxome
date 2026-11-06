//! Dynamic FBA of e_coli_core in batch culture.

use std::path::Path;

#[test]
fn batch_culture_grows_then_stops() {
    let m = fluxome::read(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/e_coli_core.json")).unwrap();
    let run = m
        .dfba()
        .biomass(0.01)
        .metabolite("EX_glc__D_e", 15.0)
        .uptake("EX_glc__D_e", 10.0, 0.015)
        .metabolite("EX_ac_e", 0.0)
        .step(0.05)
        .until(16.0)
        .run()
        .unwrap();
    let first = &run.points[0];
    // exponential phase at the FBA growth rate
    assert!((first.growth - 0.8739).abs() < 1e-3, "{}", first.growth);
    let last = run.last();
    // glucose runs out before the end, and growth stops with it
    assert!(run.concentration(last, "EX_glc__D_e") < 1e-6);
    assert!(last.time < 16.0);
    // biomass yield on glucose: about 0.087 gDW/mmol at 10 mmol/gDW/h uptake
    let yield_ = (last.biomass - first.biomass) / 15.0;
    assert!(yield_ > 0.08 && yield_ < 0.1, "{yield_}");
    // concentrations never go negative, biomass never falls
    for w in run.points.windows(2) {
        assert!(w[1].biomass >= w[0].biomass);
        assert!(w[1].concentrations.iter().all(|&c| c >= 0.0));
    }
}
