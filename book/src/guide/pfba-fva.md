# Parsimony and variability

FBA gives one optimal flux distribution among many. Two analyses deal with the others: parsimonious FBA picks a specific one, and flux variability analysis maps how far each flux can move.

## Parsimonious FBA

```rust,noplayground
let p = model.pfba().run()?;
println!("growth {} with total flux {}", p.objective, p.total_flux());

let relaxed = model.pfba().fraction(0.95).run()?;   // allow 5% less growth
```

Parsimonious FBA (Lewis et al. 2010) first solves FBA. It then keeps the objective at a fraction of its optimum (all of it by default) and, among the remaining solutions, minimizes the total flux \\(\sum_j \lvert v_j \rvert\\). The idea is that a cell spends as little enzyme as it can, and enzyme scales with flux. A lower `.fraction(..)` trades growth for a lower total flux.

The result is a [`Solution`](fba.md), like FBA's. Its `objective` is the model's objective at the pFBA fluxes, and `total_flux()` is the minimized sum. On `e_coli_core`, pFBA keeps the growth rate of 0.8739 /h with a total flux of 518.42, as cobrapy reports:

```text
$ fluxome pfba e_coli_core.xml
e_coli_core  maximize BIOMASS_Ecoli_core_w_GAM

  objective   0.8739
  total flux  518.4221
  ...
```

To hold the optimum, fluxome relaxes it by a relative \\(10^{-9}\\), so that a fraction of 1 stays feasible despite rounding (see [How it works](../how-it-works/lp.md#keeping-the-optimum)).

The least total flux is unique, but the fluxes that reach it need not be. In practice pFBA fluxes are much more stable between solvers than FBA's, which is why pFBA is the usual way to report "the" flux distribution.

## Flux variability analysis

```rust,noplayground
let ranges = model.fva().run()?;                     // every reaction, at the optimum
let (min, max) = ranges["PGI"];

let some = model.fva().fraction(0.9).reactions(["PGI", "PFK"]).run()?;
for (id, min, max) in some.iter() {
    println!("{id} [{min}, {max}]");
}
```

Flux variability analysis (Mahadevan & Schilling 2003) keeps the objective at a fraction of its optimum and finds each reaction's minimum and maximum flux, two LPs per reaction.

| Setting | Default | Meaning |
|---|---|---|
| `.fraction(f)` | `1.0` | Fraction of the optimum to keep, in \\([0, 1]\\). 0 gives the ranges over the whole feasible space. |
| `.reactions([..])` | all | Reactions to analyze, by id or index. |

The `FvaResult` holds:
- `optimum`;
- each analyzed reaction's range, indexed by id: `r["PGI"]` is `(min, max)`, and `r.range("PGI")?` returns it as a `Result`;
- `iter()`, over `(id, min, max)`.

A direction with no limit gives an infinite value.

At the optimum, the fluxes of `e_coli_core`'s upper glycolysis are fixed. Ten percent below it, they are not:

```text
$ fluxome fva e_coli_core.xml PGI PFK EX_o2_e
e_coli_core  maximize BIOMASS_Ecoli_core_w_GAM

  optimum  0.8739  ranges at the optimum

  reaction    minimum    maximum
  PGI          4.8609     4.8609   fixed
  PFK          7.4774     7.4774   fixed
  EX_o2_e    -21.7995   -21.7995   fixed

$ fluxome fva e_coli_core.xml PGI PFK --fraction 0.9
...
  optimum  0.8739  ranges within 90% of the optimum

  reaction    minimum   maximum
  PGI        -14.2990    9.8388   either direction
  PFK          1.1717   25.2906
```

At 90% growth, PGI can even run backwards, with glucose routed through the pentose phosphate pathway instead.

Common uses:

- **Blocked reactions:** at `.fraction(0.0)`, a reaction whose range is \\([0, 0]\\) can't carry flux in any steady state. It is usually a gap in the network.
- **Essential directions:** a range that excludes 0 at the optimum means the reaction is needed for optimal growth.
- **Thermodynamic loops:** reactions whose ranges hit their bounds of ±1000 are often part of an internal cycle.

The LPs run in parallel over all cores (with [rayon](https://docs.rs/rayon)). Each thread works through a block of neighboring reactions, and each solve starts from the previous one's basis.

### Loopless ranges

Plain FVA ranges include fluxes that only internal cycles reach. In e_coli_core, for example, succinate dehydrogenase (SUCDi) and fumarate reductase (FRD7) can run against each other at up to 1000. `.loopless()` restricts the ranges to flux distributions without cycles:

```rust,noplayground
let ranges = model.fva().fraction(0.9).loopless().run()?;   // fluxome fva MODEL --loopless
```

Each extreme of the plain LP is first checked with [CycleFreeFlux](fba.md#loops), both as it is and with the reaction held at its extreme. If removing the cycles keeps the extreme, a loopless distribution reaches it, which is the usual case. The few extremes that cycles reach are re-solved as a MILP with the loop law (Schellenberger et al. 2011). Each internal reaction then gets a direction switch and an energy from metabolite potentials, which no cycle can satisfy. The result is exact.

cobrapy's `loopless=True` uses a heuristic for those few extremes and can underestimate them. In e_coli_core at 90% of the optimum, cobrapy gives FRD7 a maximum of 0. FRD7 actually reaches 0.513 without any cycle, which you can confirm by blocking SUCDi and maximizing FRD7.

The cost depends on how many extremes only cycles reach. For iML1515, that is 72 extremes, and the whole run takes 16 s. Models whose internal reactions are bounded at ±999999, such as iJN746, have hundreds of extremes that only cycles reach. Each of them needs a MILP of a few seconds to minutes, so exact loopless FVA there takes many minutes. Restricting it to the reactions of interest (`.reactions([..])`) keeps it fast.
