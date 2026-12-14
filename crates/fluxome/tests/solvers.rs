//! Every available solver gives the same answers as feasible: optima, flux
//! ranges, deletions, duals and statuses. Run with `--features highs` or
//! `--features glpk` to cover HiGHS or GLPK.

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

/// Checks that `sol`'s duals prove it optimal: each reaction's reduced cost
/// is `c - Aᵀy` over the metabolites' and constraints' duals, with the sign
/// its bounds allow (this is a maximization). Degenerate LPs have many
/// optimal duals, and solvers may pick different ones, so duals are checked
/// this way rather than compared.
fn assert_optimal_duals(model: &Model, sol: &fluxome::Solution, solver: Solver) {
    let tol = 1e-6;
    let mut ay = vec![0.0; model.num_reactions()];
    for (j, r) in model.reactions().iter().enumerate() {
        for &(i, a) in &r.metabolites {
            ay[j] += a * sol.shadow_price(i).unwrap();
        }
    }
    for c in model.constraints() {
        let y = sol.dual(c.id.as_str()).unwrap();
        let activity: f64 = c.reactions.iter().map(|&(j, a)| a * sol[j]).sum();
        let (at_lower, at_upper) = ((activity - c.lower_bound).abs() < tol, (activity - c.upper_bound).abs() < tol);
        assert!(y.abs() < tol || at_lower || at_upper, "{solver}: dual {y} of slack constraint {}", c.id);
        for &(j, a) in &c.reactions {
            ay[j] += a * y;
        }
    }
    for (j, r) in model.reactions().iter().enumerate() {
        let d = sol.reduced_cost(j).unwrap();
        let expected = r.objective_coefficient - ay[j];
        assert!((d - expected).abs() < tol, "{solver}: reduced cost of {} is {d}, c - Aᵀy is {expected}", r.id);
        let (x, lb, ub) = (sol[j], r.lower_bound, r.upper_bound);
        let (at_lower, at_upper) = ((x - lb).abs() < tol, (x - ub).abs() < tol);
        let ok = match (at_lower, at_upper) {
            (true, true) => true,
            (false, false) => d.abs() < tol,
            // maximizing: raising x from its lower bound mustn't help
            (true, false) => d < tol,
            (false, true) => d > -tol,
        };
        assert!(ok, "{solver}: reduced cost {d} of {} at {x} in [{lb}, {ub}]", r.id);
    }
}

#[test]
fn optima_and_duals_agree() {
    let mut model = ecoli();
    model.constrain("budget", [("PGK", -1.0), ("PYK", 1.0)], ..=12.0).unwrap();
    let reference = model.problem().solve().unwrap();
    assert_optimal_duals(&model, &reference, Solver::Feasible);
    for solver in others() {
        let sol = model.problem_with(solver).unwrap().solve().unwrap();
        assert!(close(sol.objective, reference.objective, 1e-7), "{solver}: {}", sol.objective);
        assert_optimal_duals(&model, &sol, solver);
        // the budget's dual is unique here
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
        if solver == Solver::Glpk {
            // GLPK's branch and bound doesn't finish ROOM's MILP in
            // reasonable time (as with cobrapy), so check its LP relaxation
            let r = mutant.room(&wt).linear().solver(solver).run().unwrap();
            let reference = mutant.room(&wt).linear().run().unwrap();
            assert!(
                close(r.objective, reference.objective, 1e-6),
                "{solver}: linear ROOM growth {} vs {}",
                r.objective,
                reference.objective
            );
        } else {
            let r = mutant.room(&wt).solver(solver).run().unwrap();
            assert!(r.objective > 0.8, "{solver}: ROOM growth {}", r.objective);
        }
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

#[test]
fn repeated_lp_terms_agree_across_backends() {
    for solver in Solver::available() {
        let mut lp = solver.backend().unwrap();
        let x = lp.add_column(0., 2., 0.);
        let terms = [(x, 1e16), (x, 1.), (x, -1e16)];
        lp.add_row(&terms, f64::NEG_INFINITY, 1.);
        lp.set_objective(&terms, true);
        let sol = lp.solve().unwrap();
        assert_eq!((sol.objective, sol.values[x]), (1., 1.), "{solver:?}");
    }
}
