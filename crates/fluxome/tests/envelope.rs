//! Production envelopes, phase planes and minimal media on e_coli_core.
//! Reference values are cobrapy's (0.29, GLPK): `production_envelope(model,
//! [x], objective="EX_ac_e", points=5)`, `production_envelope(model,
//! ["EX_glc__D_e", "EX_o2_e"], points=4)` and `minimal_medium(model, 0.1)`.

use std::path::Path;

use fluxome::Model;

fn ecoli() -> Model {
    fluxome::read(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/e_coli_core.json")).unwrap()
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol * b.abs().max(1.0)
}

#[test]
fn acetate_against_growth_matches_cobrapy() {
    let model = ecoli();
    let e = model.envelope("EX_ac_e").points(5).run().unwrap();
    assert_eq!(e.x_ids(), ["BIOMASS_Ecoli_core_w_GAM"]);
    assert_eq!(e.carbon_source_ids(), ["EX_glc__D_e"]);
    let x = [0.0, 0.2184803767, 0.4369607535, 0.6554411302, 0.8739215070];
    let max = [20.0, 16.6794259941, 13.3588519882, 9.1917253638, 0.0];
    let carbon = [0.6666666667, 0.55598086647, 0.44529506627, 0.30639084546, 0.0];
    assert_eq!(e.len(), 5);
    for (k, p) in e.iter().enumerate() {
        assert!(close(p.x[0], x[k], 1e-8), "x {k}: {}", p.x[0]);
        assert_eq!(p.min, Some(0.0));
        assert!(close(p.max.unwrap(), max[k], 1e-7), "max {k}: {:?}", p.max);
        assert!(close(p.carbon_yield_max.unwrap(), carbon[k], 1e-7), "yield {k}: {:?}", p.carbon_yield_max);
        assert_eq!(p.carbon_yield_min, Some(0.0));
    }
    assert_eq!(e.axis("BIOMASS_Ecoli_core_w_GAM").unwrap().len(), 5);
    assert!(e.axis("EX_ac_e").is_err());
}

#[test]
fn acetate_against_glucose_matches_cobrapy() {
    let model = ecoli();
    let e = model.envelope("EX_ac_e").x(["EX_glc__D_e"]).points(5).run().unwrap();
    let x = [-10.0, -7.6198571429, -5.2397142857, -2.8595714286, -0.4794285714];
    let max = [20.0, 15.2397142857, 10.4794285714, 5.7191428571, 0.0];
    for (k, p) in e.iter().enumerate() {
        assert!(close(p.x[0], x[k], 1e-8), "x {k}: {}", p.x[0]);
        assert_eq!(p.min, Some(0.0));
        assert!(close(p.max.unwrap(), max[k], 1e-7), "max {k}: {:?}", p.max);
        // acetate (2 C) from glucose (6 C): at most 2/3 of the carbon
        let carbon = if k < 4 { 2.0 / 3.0 } else { 0.0 };
        assert!(close(e[k].carbon_yield_max.unwrap(), carbon, 1e-7), "yield {k}");
    }
}

#[test]
fn phase_plane_matches_cobrapy() {
    let model = ecoli();
    let plane = model.phase_plane("EX_glc__D_e", "EX_o2_e").points(4).run().unwrap();
    // cobrapy's flux_maximum; None where infeasible (NaN)
    let growth = [
        Some(0.0),
        Some(0.4575444504),
        Some(0.8326136427),
        Some(0.2116629497),
        None,
        Some(0.0219359882),
        Some(0.4794804387),
        Some(0.1150003187),
        None,
        None,
        Some(0.0438719764),
        Some(0.0183376877),
        None,
        None,
        None,
        None,
    ];
    assert_eq!(plane.len(), 16);
    for (a, b) in plane.axis(1).iter().zip([-60.0, -40.0, -20.0, 0.0]) {
        assert!(close(*a, b, 1e-9), "{a} vs {b}");
    }
    for (k, (p, z)) in plane.iter().zip(growth).enumerate() {
        match (p.objective, z) {
            (Some(a), Some(b)) => assert!(close(a, b, 1e-7), "point {k}: {a} vs {b}"),
            (a, b) => assert_eq!(a, b, "point {k}"),
        }
    }
    // the slopes are the optimum's derivatives along each axis
    let p = plane.at(0, 2);
    assert!(close(p.x[0], -10.0, 1e-9) && close(p.x[1], -20.0, 1e-9));
    assert_eq!(p.shadow_prices.len(), model.num_metabolites());
    assert!(plane.shadow_price(2, "glc__D_e").unwrap().is_finite());
    let h = 1e-3;
    let mut m = model.clone();
    for (id, v) in [("EX_glc__D_e", -10.0 + h), ("EX_o2_e", -20.0)] {
        let j = m.require_reaction(id).unwrap();
        m.reactions_mut()[j].lower_bound = v;
        m.reactions_mut()[j].upper_bound = v;
    }
    let z = m.fba().unwrap().objective;
    assert!(close((z - p.objective.unwrap()) / h, p.slopes[0], 1e-4), "{} vs {:?}", (z - p.objective.unwrap()) / h, p.slopes);
}

#[test]
fn minimal_medium_matches_cobrapy() {
    let model = ecoli();
    let medium = model.minimal_medium().growth(0.1).run().unwrap();
    assert!(close(medium.total(), 6.7870575, 1e-7), "{}", medium.total());
    assert_eq!(medium.ids(), ["EX_glc__D_e", "EX_nh4_e", "EX_o2_e", "EX_pi_e"]);
    // fixed by the biomass reaction
    assert!(close(medium["EX_nh4_e"], 0.54528, 1e-7));
    assert!(close(medium.uptake("EX_pi_e").unwrap(), 0.36787, 1e-7));
    assert_eq!(medium["EX_co2_e"], 0.0);
    assert!(medium.uptake("EX_nope").is_err());

    let faster = model.minimal_medium().growth(0.5).run().unwrap();
    assert!(close(faster.total(), 22.74862083333335, 1e-7), "{}", faster.total());

    // without oxygen: anaerobic growth needs only three uptakes
    let fewest = model.minimal_medium().growth(0.1).minimize_components().run().unwrap();
    assert_eq!(fewest.ids(), ["EX_glc__D_e", "EX_nh4_e", "EX_pi_e"]);
    let media = model.minimal_medium().growth(0.1).alternatives(5).unwrap();
    assert_eq!(media.len(), 1);
    assert_eq!(media[0].ids(), fewest.ids());

    assert!(model.minimal_medium().growth(1.0).run().unwrap_err().is_infeasible());
}

#[test]
fn reversed_exchanges_import_forwards() {
    // `<=> glc_e` imports with positive flux
    let mut m = Model::new("toy");
    m.reaction("EX_glc", "<=> glc_e").unwrap().bounds(-1000.0..=10.0);
    m.reaction("EX_o2", "o2_e <=>").unwrap().bounds(-1000.0..=1000.0);
    m.reaction("GROW", "glc_e + o2_e -> ").unwrap().bounds(0.0..=1000.0);
    m.maximize("GROW").unwrap();
    let medium = m.minimal_medium().growth(2.0).run().unwrap();
    assert_eq!(medium.iter().collect::<Vec<_>>(), [("EX_glc", 2.0), ("EX_o2", 2.0)]);
    let fewest = m.minimal_medium().growth(2.0).minimize_components().run().unwrap();
    assert_eq!(fewest.len(), 2);
}

#[test]
fn unbounded_and_infeasible_grid_points_are_distinct() {
    let mut model = Model::default();
    for id in ["x", "y", "z"] {
        model.add_reaction(fluxome::Reaction { id: id.into(), ..Default::default() }).unwrap();
    }
    // Only diagonal points are feasible. The independent objective has no bounds.
    model.set_bounds("x", 0.0..=1.0).unwrap();
    model.set_bounds("y", 0.0..=1.0).unwrap();
    model.constrain("equal", [("x", 1.0), ("y", -1.0)], 0.0..=0.0).unwrap();
    model.set_bounds("z", ..).unwrap();
    model.maximize("z").unwrap();

    let envelope = model.envelope("z").x(["x", "y"]).points(2).run().unwrap();
    let plane = model.phase_plane("x", "y").points(2).run().unwrap();
    for (k, feasible) in [true, false, false, true].into_iter().enumerate() {
        let point = &envelope[k];
        assert_eq!(point.min, feasible.then_some(f64::NEG_INFINITY));
        assert_eq!(point.max, feasible.then_some(f64::INFINITY));
        assert_eq!((point.carbon_yield_min, point.carbon_yield_max), (None, None));
        assert_eq!(plane[k].objective, point.max);
        assert!(plane[k].slopes.iter().all(|v| v.is_nan()));
        assert!(plane[k].shadow_prices.is_empty());
    }
}
