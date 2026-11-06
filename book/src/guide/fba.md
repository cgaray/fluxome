# Flux balance analysis

```rust,noplayground
let sol = model.fba()?;
println!("growth {} /h, glucose {}", sol.objective, sol["EX_glc__D_e"]);
```

`fba` builds the LP of the model, with its bounds, constraints and objective, and solves it. The `Solution` it returns has:

| | |
|---|---|
| `sol.objective` | the optimal value of the objective |
| `sol["PGK"]`, `sol[3]` | a reaction's flux (panics if the id is unknown) |
| `sol.flux("PGK")?` | the same, as a `Result` |
| `sol.iter()` | `(id, flux)` for every reaction, in model order |
| `sol.active()` | the same, only fluxes that aren't zero |
| `sol.fluxes` | all fluxes as a `Vec<f64>`, in model order |
| `sol.shadow_price("atp_c")?` | the dual of a metabolite's mass balance |
| `sol.dual("pool")?` | the dual of an [extra constraint](constraints.md) |
| `sol.reduced_cost("PGK")?` | a reaction's reduced cost |
| `sol.total_flux()` | \\(\sum_j \lvert v_j \rvert\\), what [pFBA](pfba-fva.md) minimizes |

FBA's optimal *value* is unique, but the *fluxes* usually aren't: many flux distributions reach the same growth rate. `fba` returns one of them, and which one depends on the solver's path. To pick a defined one:
- [Parsimonious FBA](pfba-fva.md#parsimonious-fba) takes the solution with the least total flux.
- **Geometric FBA** takes the center of the optimal face (Smallbone & Simeonidis 2009): `model.geometric_fba().run()?`, or `fluxome fba MODEL --geometric`. It shrinks every flux's range around its center until the ranges stop shrinking, which takes a few LP rounds. On e_coli_core, it puts the SUCDi/FRD7 cycle at the middle of its range. cobrapy's `geometric_fba` keeps the cycle at its minimum there, because its constraints use the FVA minimum instead of the center.

To see how far each flux can vary, use [flux variability analysis](pfba-fva.md#flux-variability-analysis).

## Shadow prices

A metabolite's shadow price says how much the objective would change per unit of that metabolite supplied for free. The dual of an extra constraint likewise says what one more unit of capacity is worth. Duals are sensitivities in the problem's own sense, and every [solver](solvers.md) reports them with the same signs: when maximizing, a binding upper limit has a nonnegative dual.

## Solving many variants

Many studies solve the same network over and over, with only a few bounds changed: a growth curve over nutrient levels, a medium screen, a deletion scan. Building the LP once and re-solving it is much faster than calling `fba` each time. `model.problem()` gives that LP, a `FluxProblem`, which is kept between solves:

```rust,noplayground
{{#include ../../../crates/fluxome/examples/scan.rs:scan}}
```

```text
glucose  oxygen  growth
      2       0  infeasible
      2       5  0.1210
      2      20  0.1406
      5       0  0.0594
      5       5  0.2341
      5      20  0.4156
     10       0  0.2117
     10       5  0.3916
     10      20  0.8326
```

(`cargo run --release --example scan`)

A `FluxProblem` keeps the optimal basis of each solve, and the next solve starts from it. After a small change, the solver typically needs only a few iterations.

| Method | Does |
|---|---|
| `set_bounds("EX_o2_e", -5.0..=1000.0)?` | changes a reaction's bounds (any range form, as for reactions) |
| `bounds("EX_o2_e")?` | reads them |
| `maximize("ATPM")?`, `minimize(..)?`, `set_objective(terms, max)?` | changes the objective |
| `solve()?`, `optimize()?` | solves, returning the `Solution` or only its objective |
| `set_time_limit(..)`, `set_threads(..)` | solver settings ([Solvers](solvers.md)) |
| `add_column`, `add_row` | auxiliary variables and rows for new analyses ([How it works](../how-it-works/lp.md)) |

Adding rows or columns discards the stored basis, so add them once, before a series of solves. A `FluxProblem` can be cloned: one copy per thread is how fluxome parallelizes FVA and deletion scans.

## What goes in and out

```rust,noplayground
let summary = model.summary(&sol);
println!("{summary}");
```

`summary` lists the solution's exchanges: what it takes up and what it secretes, largest first. For each exchange it gives the reaction, the rate, and the share of all carbon taken up or secreted. The shares are computed from the metabolites' formulas. On the command line, use `fluxome fba MODEL --summary` (or `pfba`).

## Loops

An FBA optimum often runs some internal cycles: reactions going around in a circle, as in `A → B → C → A`. Such a cycle changes nothing outside itself, and thermodynamics forbids it. `model.remove_loops(&sol)?` removes them with CycleFreeFlux (Desouki et al. 2015). This one LP keeps every exchange and objective flux, lets each internal flux only shrink toward zero in its own direction, and minimizes the total internal flux. The result has the same objective and exchanges, and no cycles. In e_coli_core, for example, an optimum can run succinate dehydrogenase (SUCDi) and fumarate reductase (FRD7) against each other at 1000. `remove_loops` brings that flux back to 0.

On the command line, add `--loopless` to `fba` or `pfba`. pFBA solutions rarely contain loops, because a loop adds flux, but that isn't guaranteed.

## When there is no solution

```rust,noplayground
match model.fba() {
    Ok(sol) => { /* ... */ }
    Err(e) if e.is_infeasible() => { /* no flux satisfies the bounds */ }
    Err(e) if e.is_unbounded() => { /* the objective can grow without limit */ }
    Err(e) => return Err(e),
}
```

- **Infeasible** means no flux distribution satisfies all bounds and constraints. In the scan above, with 2 mmol/gDW/h of glucose and no oxygen, the cell can't even cover its fixed maintenance demand. That demand is the `ATPM` reaction, with a lower bound of 8.39 mmol ATP/gDW/h. Infeasibility like this is a biological answer, not an error.
- **Unbounded** usually points to a modeling error: an uptake left open without limit, or a loop that creates energy from nothing.
- **Stopped** (`Error::NotOptimal(Status::Stopped)`) means a time or iteration limit set in the options was hit.
