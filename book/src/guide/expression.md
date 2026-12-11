# Gene expression

```rust,noplayground
use fluxome::Expression;

let expr = Expression::read("expression.tsv")?;
let eflux = model.eflux(&expr).run()?;
let gimme = model.gimme(&expr).threshold(40.0).fraction(0.9).run()?;
let imat = model.imat(&expr).low(20.0).high(80.0).epsilon(1.0).run()?;
```

Three methods fit fluxes to expression data. E-Flux limits flux by expression, GIMME avoids lowly expressed reactions, and iMAT matches on/off calls.

## Expression data

An `Expression` maps gene ids to values. Build one from pairs (`Expression::new([("b0001", 4.2), ..])`), from a `HashMap<String, f64>` (`.into()`), or from a file with `Expression::read`. The file has two columns, gene and value, separated by tabs, commas or spaces, with an optional header line. Lines starting with `#` are comments. `NA`, `NaN` and empty values leave a gene without data, and a gene listed twice is an error.

`expr.coverage(&model)` counts the model's genes that have a value (`matched`). It also lists the `missing` genes, which have none, and the `unknown` ids, which the model doesn't have and which are ignored.

`expr.reaction_values(&model, and, or)` maps the data to reactions through their [rules](models.md#gene-reaction-rules). All three methods combine genes with `and` = min (a complex is limited by its scarcest subunit) and `or` = sum (isozymes add up). `.rules(f64::min, f64::max)` changes that. A gene without data is left out of its rule, and a reaction without a rule, or with no data for any of its genes, gets `None` and is left alone.

## E-Flux

E-Flux (Colijn et al. 2009) scales each reaction's bounds by its value divided by the largest value: \\(\[lb, ub\] \to \[lb, ub\] \cdot x_j / \max x\\). The most expressed reaction keeps its bounds, and an unexpressed one is blocked. Then the model's objective is optimized as usual.

| Setting | Default | Meaning |
|---|---|---|
| `.normalize(n)` | `Normalize::Max` | divide by the maximum, a quantile (`Normalize::Quantile(0.95)`), or a fixed value (`Normalize::Value(x)`); scales are capped at 1 |
| `.pfba(true)` | `false` | return the optimum with the least total flux |

Boundary reactions (exchanges, demands, sinks) keep their bounds and don't count toward the maximum. E-Flux needs non-negative values, so exponentiate log-scale data first. `.scales()` returns each reaction's factor, and `.model()` returns the constrained model, for FVA or sampling.

### Differences from eflux-rs

fluxome follows [eflux-rs](https://github.com/cgaray/eflux) for the rule conventions, missing genes, boundary reactions and the normalizer. There are two differences:
- **Bounds.** eflux-rs ignores the model's bounds, as the original MATLAB code did. Every reaction gets the bounds \\(\pm 1\\) scaled by expression, and the medium is reopened. fluxome scales the model's own bounds and keeps its medium. With uniform bounds \\(\pm B\\) the two are the same up to a factor of \\(B\\): on eflux-rs's toy model, fluxome gives 800 and 200 where eflux-rs gives 0.8 and 0.2, the same log ratio of −2.
- **Zero expression.** eflux-rs leaves a reaction whose value is 0 unconstrained, as the MATLAB code did. fluxome blocks it, as the method prescribes.

## GIMME

GIMME (Becker & Palsson 2008) keeps the objective within `fraction` of its optimum and minimizes the flux through reactions expressed below a threshold \\(t\\):

\\[ \min \sum_{x_j < t} (t - x_j)\,\lvert v_j \rvert \\]

It solves one LP, with \\(\lvert v_j \rvert\\) split as in [pFBA](pfba-fva.md#parsimonious-fba). The minimum is the *inconsistency score*: 0 when the objective needs no reaction below the threshold.

| Setting | Default | Meaning |
|---|---|---|
| `.threshold(t)` | the median reaction value | reactions below it are penalized |
| `.fraction(f)` | `0.9` | fraction of the optimum to keep |

The `GimmeResult` has the `solution`, the `inconsistency` score, the `threshold` used, and `used_below`, the reactions below the threshold that still carry flux. Index it by reaction id for fluxes: `gimme["PGI"]`.

## iMAT

iMAT (Shlomi et al. 2008; Zur et al. 2010) calls reactions with values of at least `high` *highly* expressed and those with values of at most `low` *lowly* expressed. It then finds the fluxes in which the most highly expressed reactions carry flux of at least \\(\epsilon\\) in either direction, and the most lowly expressed ones carry none. It's a MILP with one or two binary variables per call, in the usual big-M form (see the `fluxome::expression::imat` docs).

| Setting | Default | Meaning |
|---|---|---|
| `.low(l)` | 25th percentile of the reaction values | at most this: should be off |
| `.high(h)` | 75th percentile | at least this: should be on |
| `.epsilon(e)` | `1.0` | least flux of an active reaction |

The `ImatResult` has the `solution` and the reactions it called `high` and `low`. Of those, `active` lists the highly expressed reactions that carry flux and `inactive` the lowly expressed ones that carry none. `score()` is their total, the number of calls the fluxes agree with. iMAT doesn't optimize the model's objective. To require growth, set a lower bound on the biomass reaction first.

E-Flux and GIMME are single LPs and take milliseconds, even at genome scale. iMAT is a MILP and much harder.
- **Tighter bounds first:** before building the MILP, one FVA over the whole feasible space finds each expressed reaction's real flux range. The big-M rows use that range instead of the model's ±1000 bounds, which makes the relaxation much tighter.
- **Timings:** with synthetic expression, feasible solves `e_coli_core` in about 0.1 s. On iML1515, with 1,165 calls, HiGHS takes about 35 s.
- **Large models:** for genome-scale iMAT, use HiGHS (`.solver(Solver::Highs)`, see [Solvers](solvers.md)), or set a time limit. `.time_limit(Duration::from_secs(60))` (`--time-limit 60`) stops the search and keeps the best solution found; `result.solution.optimal` says whether it was proven optimal.

`cargo run --release --features highs --example expression_bench -- MODEL` times all three methods.

## Command line

```text
$ fluxome gimme e_coli_core.json expression.tsv
e_coli_core  maximize BIOMASS_Ecoli_core_w_GAM

  objective             0.7865
  threshold             70.0000
  inconsistency         8862.4300
  used below threshold  16
  expression            137 of 137 genes

  reaction                       flux
  ATPS4r                      39.3209   below threshold
  CYTBD                       36.4519   below threshold
  ...
```

`fluxome eflux MODEL EXPRESSION` takes `--normalize max|p95|VALUE` and `--pfba`. `fluxome gimme` takes `--threshold` and `--fraction`, and `fluxome imat` takes `--low`, `--high` and `--epsilon`. All three accept `--and min|max|sum` and `--or min|max|sum`. In iMAT's table, each called reaction is marked `high` or `low`, and flagged when the fluxes disagree with its call. With `--tsv` the calls are in a `call` column, and with `--json` the lists are under `high_reactions`, `low_reactions`, `active` and `inactive`.

## Context-specific models: FASTCORE

Instead of fitting fluxes, FASTCORE (Vlassis et al. 2014) builds a smaller model for one context, such as a tissue, a condition or a cell line. You give it the *core*: reactions known to be active, often those whose genes are highly expressed. It returns a small set of reactions that contains the core and is *consistent*: every reaction in it can carry flux.

```rust,noplayground
let consistent = model.fastcc().run()?;                     // first drop blocked reactions
let mut m = model.clone();
m.remove_reactions(model.reactions().iter().map(|r| r.id.as_str()).filter(|id| !consistent.iter().any(|c| c == id)).collect::<Vec<_>>())?;
let kept = m.fastcore(core_ids).run()?;                    // reaction ids of the context model
```

```console
$ fluxome fastcc recon.xml --out consistent.xml
$ fluxome fastcore consistent.xml @core.txt --out tissue.xml
```

Both use the paper's LPs, a handful of them instead of an FVA's two per reaction, and warm-start each one from the last. fluxome differs from the paper in one respect:
- **The paper:** a fixed threshold \\(\epsilon = 10^{-4}\\) decides what "carries flux" means. Genome-scale models make trace cofactors at fluxes far below that, so FASTCC can call their reactions blocked. Removing them can leave the biomass reaction unable to carry flux.
- **fluxome:** each reaction that FASTCC rejects is confirmed with a direct maximization, and a core reaction that can't reach \\(\epsilon\\) only has to carry half of what it can.

The result is that FASTCC agrees with FVA exactly. On iML1515, both find 1,744 reactions that can carry flux, and FASTCC takes 4 s. FASTCORE's models are consistent and, with the biomass reaction in the core, grow.
