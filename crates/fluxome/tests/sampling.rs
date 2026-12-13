//! Flux sampling on e_coli_core: feasibility, agreement with FVA, the
//! objective cutoff and reproducibility.

use std::path::Path;

use fluxome::{Model, Samples};

fn ecoli() -> Model {
    fluxome::read(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/e_coli_core.json")).unwrap()
}

/// The largest violation of mass balance, bounds and constraints.
fn violations(m: &Model, s: &Samples) -> (f64, f64, f64) {
    let rows = m.stoichiometry_rows();
    let (mut balance, mut bounds, mut constraints) = (0.0f64, 0.0f64, 0.0f64);
    for v in s {
        assert_eq!(v.len(), m.num_reactions());
        for row in &rows {
            balance = balance.max(row.iter().map(|&(j, c)| c * v[j]).sum::<f64>().abs());
        }
        for (r, &x) in m.reactions().iter().zip(v) {
            bounds = bounds.max(r.lower_bound - x).max(x - r.upper_bound);
        }
        for c in m.constraints() {
            let x: f64 = c.reactions.iter().map(|&(j, a)| a * v[j]).sum();
            constraints = constraints.max(c.lower_bound - x).max(x - c.upper_bound);
        }
    }
    (balance, bounds, constraints)
}

#[test]
fn samples_are_feasible_and_within_fva_ranges() {
    let m = ecoli();
    let s = m.sample(300).run().unwrap();
    assert_eq!(s.num_samples(), 300);
    assert_eq!(s.num_reactions(), 95);
    assert_eq!(s.iter().len(), 300);
    let (balance, bounds, _) = violations(&m, &s);
    assert!(balance < 1e-6, "max |S v| = {balance}");
    assert!(bounds < 1e-6, "bounds violated by {bounds}");

    let ranges = m.fva().fraction(0.0).run().unwrap();
    for (id, lo, hi) in ranges.iter() {
        let mean = s.mean(id).unwrap();
        let tol = 1e-6 * (hi - lo).abs().max(1.0);
        assert!(lo - tol <= mean && mean <= hi + tol, "{id}: mean {mean} outside [{lo}, {hi}]");
        let (q05, q50, q95) = (s.quantile(id, 0.05).unwrap(), s.quantile(id, 0.5).unwrap(), s.quantile(id, 0.95).unwrap());
        assert!(q05 <= q50 && q50 <= q95, "{id}");
    }
    // the samples spread: a free reaction isn't stuck at one value
    assert!(s.std_dev("PGI").unwrap() > 0.1);
    // fixed by the medium
    assert!(s["ATPM"].iter().all(|&v| v >= 8.39 - 1e-6));
}

#[test]
fn indexing_and_statistics() {
    let m = ecoli();
    let s = m.sample(100).thinning(20).run().unwrap();
    let pgk = m.require_reaction("PGK").unwrap();
    assert_eq!(&s["PGK"], &s[pgk]);
    assert_eq!(s["PGK"].len(), 100);
    assert_eq!(s.column("PGK").unwrap(), s.iter().map(|v| v[pgk]).collect::<Vec<_>>().as_slice());
    assert_eq!(s.point(3)[pgk], s["PGK"][3]);
    let sorted = {
        let mut c = s["PGK"].to_vec();
        c.sort_by(f64::total_cmp);
        c
    };
    assert_eq!(s.quantile("PGK", 0.0).unwrap(), sorted[0]);
    assert_eq!(s.quantile("PGK", 1.0).unwrap(), sorted[99]);
    let mean = s.mean("PGK").unwrap();
    assert!((mean - sorted.iter().sum::<f64>() / 100.0).abs() < 1e-9);
    assert!(s.quantile("PGK", 1.5).is_err());
    assert!(s.column("pgk").unwrap_err().to_string().contains("did you mean \"PGK\"?"));
    assert!(m.sample(10).thinning(0).run().is_err());
    assert!(m.sample(10).fraction(1.5).run().is_err());
    assert_eq!(m.sample(0).run().unwrap().num_samples(), 0);
}

#[test]
fn objective_cutoff() {
    let m = ecoli();
    let optimum = m.fba().unwrap().objective;
    let s = m.sample(200).fraction(0.9).run().unwrap();
    let (balance, bounds, _) = violations(&m, &s);
    assert!(balance < 1e-6 && bounds < 1e-6, "{balance} {bounds}");
    let growth = &s["BIOMASS_Ecoli_core_w_GAM"];
    assert!(growth.iter().all(|&g| g >= 0.9 * optimum - 1e-6), "{:?}", growth.iter().copied().fold(f64::INFINITY, f64::min));
    assert!(growth.iter().all(|&g| g <= optimum + 1e-6));

    // at the optimum, the fluxes FVA finds fixed stay fixed
    let s = m.sample(100).fraction(1.0).run().unwrap();
    let (balance, bounds, _) = violations(&m, &s);
    assert!(balance < 1e-6 && bounds < 1e-6, "{balance} {bounds}");
    assert!(s["BIOMASS_Ecoli_core_w_GAM"].iter().all(|&g| (g - optimum).abs() < 1e-6));
    assert!(s["PGI"].iter().all(|&v| (v - 4.8609).abs() < 1e-3));
}

#[test]
fn constraints_are_kept() {
    let mut m = ecoli();
    // cap the summed flux through two parallel routes
    m.constrain("cap", [("PGI", 1.0), ("G6PDH2r", 1.0)], ..=6.0).unwrap();
    m.constrain("pair", [("PFK", 1.0), ("FBA", -1.0)], 0.0..=0.5).unwrap();
    let s = m.sample(200).run().unwrap();
    let (balance, bounds, constraints) = violations(&m, &s);
    assert!(balance < 1e-6 && bounds < 1e-6 && constraints < 1e-6, "{balance} {bounds} {constraints}");
    let cap: Vec<f64> =
        s.iter().map(|v| v[m.require_reaction("PGI").unwrap()] + v[m.require_reaction("G6PDH2r").unwrap()]).collect();
    assert!(cap.iter().any(|&x| x < 5.0));
}

#[test]
fn same_seed_same_samples() {
    let m = ecoli();
    assert_eq!(m.sample(0).run().unwrap().num_samples(), 0);
    assert!(m.sample(usize::MAX).run().is_err());
    let a = m.sample(65).thinning(10).seed(7).run().unwrap();
    let b = m.sample(65).thinning(10).seed(7).run().unwrap();
    let c = m.sample(65).thinning(10).seed(8).run().unwrap();
    assert_eq!(a.as_slice(), b.as_slice());
    assert_ne!(a.as_slice(), c.as_slice());
    // and on any number of threads
    let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
    let d = pool.install(|| m.sample(65).thinning(10).seed(7).run().unwrap());
    assert_eq!(a.as_slice(), d.as_slice());
}

#[test]
fn uniform_on_a_triangle() {
    // A -> B or A -> C with at most 10 of A: the flux space of (to_b, to_c)
    // is the triangle x, y >= 0, x + y <= 10
    let mut m = Model::new("triangle");
    m.reaction("uptake", "-> A").unwrap().upper(10.0);
    m.reaction("to_b", "A -> B").unwrap();
    m.reaction("to_c", "A -> C").unwrap();
    m.reaction("out_b", "B ->").unwrap();
    m.reaction("out_c", "C ->").unwrap();
    let s = m.sample(2000).seed(3).run().unwrap();
    // uniform: each leg averages 10/3; the uptake x + y has density 2s/100,
    // so mean 20/3 and median 10/sqrt(2)
    for (id, mean) in [("to_b", 10.0 / 3.0), ("to_c", 10.0 / 3.0), ("uptake", 20.0 / 3.0)] {
        let m = s.mean(id).unwrap();
        assert!((m - mean).abs() < 0.2, "{id}: mean {m}, expected {mean}");
    }
    let median = s.quantile("uptake", 0.5).unwrap();
    assert!((median - 10.0 / 2f64.sqrt()).abs() < 0.25, "{median}");
    assert!(s.iter().all(|v| (v[0] - v[1] - v[2]).abs() < 1e-9 && v[1] >= 0.0 && v[2] >= 0.0 && v[0] <= 10.0));
}

#[test]
fn zero_fraction_preserves_both_directions() {
    let mut m = Model::new("reversible");
    m.reaction("in", "<-> A").unwrap().lower(-1.0).upper(1.0);
    m.reaction("out", "A <->").unwrap().lower(-1.0).upper(1.0);
    m.maximize("in").unwrap();
    let all = m.sample(512).seed(1).run().unwrap();
    let zero = m.sample(512).seed(1).fraction(0.0).run().unwrap();
    assert!(zero.quantile("in", 0.05).unwrap() < -0.8);
    assert!(zero.quantile("in", 0.95).unwrap() > 0.8);
    assert!(zero.as_slice() == all.as_slice());
}
