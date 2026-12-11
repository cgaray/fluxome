# Solvers

fluxome solves its LPs with a backend that you choose:

| Solver | What it is | How to get it |
|---|---|---|
| `feasible` (default) | a pure-Rust simplex solver | always included |
| `highs` | [HiGHS](https://highs.dev), through its C API | the `highs` cargo feature (needs cmake and a C++ compiler) |
| `glpk` | [GLPK](https://www.gnu.org/software/glpk/), through its C API | the `glpk` cargo feature, with GLPK installed (Homebrew `glpk`, Debian `libglpk-dev`; or set `GLPK_LIB_DIR`) |

All three give the same answers: the same optima, flux ranges, deletion results and statuses, and duals that prove the optimum (with the same signs; a degenerate LP has several optimal duals, and solvers may pick different ones). The test suite checks this on every run of CI.

**GLPK** is the solver cobrapy uses by default. It is GPL software, so it is never part of a default build: fluxome links to your installed GLPK only when built with the `glpk` feature, and such a build, if you pass it on, carries GLPK's GPL terms. GLPK is fast on the LPs of FVA and deletion scans, but its branch and bound can take very long on the larger MILPs (ROOM, iMAT, loopless FVA), as in cobrapy; use HiGHS or feasible for those.

## Choosing one

For one analysis:

```rust,noplayground
let ranges = model.fva().solver(Solver::Highs).run()?;
let lp = model.problem_with(Solver::Highs)?;
```

For the whole program:

```rust,noplayground
fluxome::solver::set_default_solver(Solver::Highs)?;
```

On the command line, use `--solver highs` or set `FLUXOME_SOLVER=highs`. The CLI includes HiGHS when it is built with `cargo install fluxome-cli --features highs`, and GLPK with `--features glpk` (both: `--features highs,glpk`).

Asking for a solver that this build doesn't include is an error, not a silent fallback. `Solver::available()` lists the solvers that are included.

## Solver settings

`FluxProblem` has the settings every backend understands:

| Method | Does |
|---|---|
| `set_time_limit(Duration::from_secs(10))` | stops a solve at the limit, with `Status::Stopped` |
| `set_threads(1)` | threads per solve; 0 (the default) lets the solver decide |
| `clear_basis()` | makes the next solve start cold |

Parallel analyses set one thread per solve themselves, because they already keep every core busy.

To change a backend's own settings, reach the backend's type:

```rust,noplayground
use fluxome::solver::{FeasibleLp, HighsLp};

let mut p = model.problem();
if let Some(lp) = p.backend_mut::<FeasibleLp>() {
    lp.options_mut().primal_tol = 1e-9;          // feasible's Options
}

let mut p = model.problem_with(Solver::Highs)?;
if let Some(lp) = p.backend_mut::<HighsLp>() {
    lp.set_option("simplex_strategy", "4")?;     // any HiGHS option, by name
}
```

## Another solver

To use any other LP solver, such as Gurobi, CPLEX or Clp, implement the `fluxome::solver::LpSolver` trait. Then give an empty LP of it to `FluxProblem::with_backend(&model, Box::new(MyLp::new()))`. The trait asks for about a dozen methods:
- add columns and rows;
- change bounds and the objective;
- solve, returning values, duals and reduced costs;
- clone.

A backend should keep its last optimal basis and start the next solve from it. Every analysis re-solves one LP many times, and warm starts are where most of the speed comes from. The trait's documentation gives the conventions for indices, infinite bounds and dual signs.
