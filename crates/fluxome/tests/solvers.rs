//! Every available solver gives the same answers as feasible: optima, flux
//! ranges, deletions, duals and statuses. Run with `--features highs` to
//! cover HiGHS.

use std::path::Path;

use fluxome::{Model, Solver};

fn ecoli() -> Model {
    fluxome::read(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/e_coli_core.json")).unwrap()
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol * b.abs().max(1.0)
}

fn others() -> impl Iterator<Item = Solver> {
    Solver::available().filter(|&s| s != Solver::Feasible)
}

#[test]
fn optima_and_duals_agree() {
    let mut model = ecoli();
    model.constrain("budget", [("PGK", -1.0), ("PYK", 1.0)], ..=12.0).unwrap();
    let reference = model.problem().solve().unwrap();
    for solver in others() {
        let sol = model.problem_with(solver).unwrap().solve().unwrap();
        assert!(close(sol.objective, reference.objective, 1e-7), "{solver}: {}", sol.objective);
        for met in ["atp_c", "glc__D_e", "nadh_c"] {
            let (a, b) = (sol.shadow_price(met).unwrap(), reference.shadow_price(met).unwrap());
            assert!(close(a, b, 1e-6), "{solver}: shadow price of {met}: {a} vs {b}");
        }
        let (a, b) = (sol.dual("budget").unwrap(), reference.dual("budget").unwrap());
        assert!(close(a, b, 1e-6), "{solver}: dual of the budget: {a} vs {b}");
    }
}

#[test]
fn analyses_agree() {
    let model = ecoli();
    let pfba = model.pfba().run().unwrap();
    let fva = model.fva().fraction(0.9).run().unwrap();
    let deletions = model.deletions().run().unwrap();
    let wt = model.pfba().run().unwrap();
    let mutant = model.without_genes(["b4025"]).unwrap();
    let moma = mutant.moma(&wt).run().unwrap();
    for solver in others() {
        let m = mutant.moma(&wt).solver(solver).run().unwrap();
        assert!(close(m.objective, moma.objective, 1e-6), "{solver}: MOMA growth {} vs {}", m.objective, moma.objective);
        let r = mutant.room(&wt).solver(solver).run().unwrap();
        assert!(r.objective > 0.8, "{solver}: ROOM growth {}", r.objective);
        let p = model.pfba().solver(solver).run().unwrap();
        assert!(close(p.total_flux(), pfba.total_flux(), 1e-6), "{solver}: pFBA total flux");
        let f = model.fva().fraction(0.9).solver(solver).run().unwrap();
        for ((id, lo, hi), (_, rlo, rhi)) in f.iter().zip(fva.iter()) {
            assert!(close(lo, rlo, 1e-6) && close(hi, rhi, 1e-6), "{solver}: range of {id}: {lo}..{hi} vs {rlo}..{rhi}");
        }
        let d = model.deletions().solver(solver).run().unwrap();
        for (a, b) in d.iter().zip(deletions.iter()) {
            match (a.objective, b.objective) {
                (Some(x), Some(y)) => assert!(close(x, y, 1e-6), "{solver}: deleting {a}: {x} vs {y}"),
                (x, y) => assert_eq!(x.is_some(), y.is_some(), "{solver}: deleting {a}"),
            }
        }
    }
}

#[test]
fn statuses_agree() {
    for solver in Solver::available() {
        let mut model = ecoli();
        model.reaction_mut("ATPM").unwrap().lower(500.0);
        assert!(model.problem_with(solver).unwrap().solve().unwrap_err().is_infeasible(), "{solver}");
        let mut model = Model::default();
        model.reaction("in", "-> x").unwrap().bounds(0.0..);
        model.reaction("out", "x ->").unwrap().bounds(0.0..).objective(1.0);
        assert!(model.problem_with(solver).unwrap().solve().unwrap_err().is_unbounded(), "{solver}");
    }
}

#[test]
fn unavailable_solvers_are_an_error() {
    for solver in Solver::ALL.into_iter().filter(|s| !s.is_available()) {
        assert!(ecoli().problem_with(solver).is_err());
        assert!(fluxome::solver::set_default_solver(solver).is_err());
    }
    assert_eq!("HiGHS".parse::<Solver>().unwrap(), Solver::Highs);
    assert!("gurobi".parse::<Solver>().is_err());
}
