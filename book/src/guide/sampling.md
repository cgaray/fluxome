# Flux sampling

FVA gives each flux's extremes. Sampling gives the distribution in between: flux distributions drawn uniformly from the feasible space, so that every flux has a mean, a spread and quantiles.

```rust,noplayground
let samples = model.sample(1000).run()?;             // the whole feasible space
let pgi: &[f64] = &samples["PGI"];                   // PGI's flux in every sample
println!("PGI {:.2} ± {:.2}", samples.mean("PGI")?, samples.std_dev("PGI")?);
println!("median {:.2}", samples.quantile("PGI", 0.5)?);

let near = model.sample(1000).fraction(0.9).seed(1).run()?;  // growth ≥ 90% of the optimum
for v in &near {
    // v: one sample's fluxes, in model order
}
```

| Setting | Default | Meaning |
|---|---|---|
| `.fraction(f)` | none | Keep the objective within a fraction of its optimum, as FVA does. Zero or no fraction leaves the objective unconstrained. |
| `.thinning(k)` | `100` | Steps of the random walk between kept samples. |
| `.seed(s)` | `0` | Seed of the random walk. |
| `.solver(s)` | default | [LP solver](solvers.md) of the warmup LPs. |

`Samples` is a samples × reactions matrix:
- `s["PGI"]` is a reaction's samples as a `[f64]` (`s.column("PGI")?` returns it as a `Result`);
- `mean`, `std_dev` and `quantile` (linear interpolation, as numpy's default) summarize one reaction;
- `iter()` goes over the samples, each a `&[f64]` in model order; `as_slice()` is the whole row-major matrix.

## The method

fluxome uses OptGP (Megchelenbrink et al. 2014), the sampler cobrapy uses by default. It is a parallel version of artificial centering hit-and-run (ACHR):

1. **Warmup.** Each reaction is minimized and maximized, as in FVA. The optimal flux distributions are the warmup points, and their mean is the center.
2. **Random walk.** Each step picks a random warmup point and moves along the direction from the center to it. The step goes to a uniformly random point of the segment that the bounds, the [constraints](constraints.md) and the objective cutoff leave. Every `thinning` steps the current point is kept as a sample, and the center moves to the mean of the samples so far.

The directions are differences of steady states, so every point satisfies \\(S v = 0\\). Rounding errors still add up over many steps, so each sample is projected back onto the mass balances (with a QR factorization computed once). On e_coli_core, \\(\max \lvert S v \rvert\\) stays near \\(10^{-11}\\); on iML1515, below \\(10^{-9}\\).

Reactions with no range (blocked, or fixed by the cutoff) are fixed at their value and left out of the walk.

## Cost

The warmup costs up to two LPs per reaction, as much as FVA. The walk itself needs no LPs: a step costs a pass over the reactions and constraints, and n samples take n × `thinning` steps. Chains run in parallel over all cores.

| Model | 1000 samples |
|---|---|
| e_coli_core (95 reactions) | 0.02 s |
| iML1515 (2,712 reactions) | ~7 s (~3 s at `.fraction(0.9)`), almost all of it warmup LPs |

Samples are reproducible: the same seed gives the same samples, on any number of threads. The walk is split into a fixed number of chains, each with its own random stream.

At 90% of the optimal growth, glucose uptake is nearly fixed, while PGI keeps a wide spread:

```text
$ fluxome sample e_coli_core.xml --fraction 0.9
e_coli_core  maximize BIOMASS_Ecoli_core_w_GAM

  samples  1000
  space    objective within 90% of the optimum
  walk     OptGP, thinning 100, seed 0

  reaction                       mean         sd         5%        50%        95%
  PFK                          8.4095     1.0266     6.8504     8.3804    10.1355
  PGI                          5.4160     2.1688     1.5769     5.5581     8.7756
  ...
  BIOMASS_Ecoli_core_w_GAM     0.7904     0.0037     0.7867     0.7894     0.7973
  EX_glc__D_e                 -9.9625     0.0359    -9.9984    -9.9737    -9.8871
```

Most of a high-dimensional polytope's volume lies near its boundary, so the growth of most samples sits close to the 90% cutoff, not at the optimum.

Piped or with `--tsv`, the output is one row per sample and one column per reaction. `--json` gives `{"reactions": [...], "samples": [[...], ...]}`.

Sampling needs a bounded flux space. A reaction whose flux can grow without limit is an error that names it. The samples are uniform over the polytope, so thermodynamically infeasible loops (fluxes at ±1000 in an internal cycle) are sampled as well.
