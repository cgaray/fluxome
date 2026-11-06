# Envelopes and media

Three questions about what a model can do with what it takes up: how much of a product it can make at a given growth rate (production envelopes), how growth depends on two uptakes (phenotype phase planes), and the least it needs to grow (minimal media).

## Production envelopes

```rust,noplayground
let e = model.envelope("EX_ac_e").points(20).run()?;              // acetate against growth
let g = model.envelope("EX_ac_e").x(["EX_glc__D_e"]).run()?;      // against glucose uptake
for p in &e {
    println!("growth {:.3}: acetate {:?} to {:?}", p.x[0], p.min, p.max);
}
```

An envelope gives the range of a target flux at each point of a grid of x fluxes. Each x axis spans its reaction's whole feasible range (FVA at fraction 0) in `points` evenly spaced values. At each point the x fluxes are fixed, and the target is minimized and maximized. This follows cobrapy's `production_envelope`.

| Setting | Default | Meaning |
|---|---|---|
| `.x([..])` | the objective | The x axis reactions. The default needs a single-reaction objective. Two or more give the grid of all combinations, the last axis varying fastest. |
| `.points(n)` | `20` | Points per axis. |
| `.carbon_sources([..])` | found | The uptakes the carbon yield counts. By default, the exchanges that take up carbon in an optimal solution. |
| `.solver(s)` | default | [LP solver](solvers.md). |

The `EnvelopeResult` is a list of `EnvelopePoint`s: `e[k]`, `e.iter()` or `for p in &e`. Each point has:
- `x`, the fixed fluxes, one per axis;
- `min` and `max` of the target, `None` where the point is infeasible;
- `carbon_yield_min` and `carbon_yield_max`: carbon atoms in the target per carbon atom taken up, from the metabolites' [formulas](quality.md).

`e.axis("EX_glc__D_e")?` gives one axis's values.

On `e_coli_core`, acetate secretion falls from 20 at no growth to 0 at the optimum:

```text
$ fluxome envelope e_coli_core.json EX_ac_e --points 8
e_coli_core  maximize BIOMASS_Ecoli_core_w_GAM

  target       EX_ac_e
  x            BIOMASS_Ecoli_core_w_GAM
  carbon from  EX_glc__D_e

  BIOMASS_Ecoli_core_w_GAM   minimum   maximum   carbon yield
                         0         0   20.0000     0 – 0.6667
                    0.1248         0   18.1025     0 – 0.6034
                    0.2497         0   16.2051     0 – 0.5402
                    0.3745         0   14.3076     0 – 0.4769
                    0.4994         0   12.4101     0 – 0.4137
                    0.6242         0   10.3541     0 – 0.3451
                    0.7491         0    5.4479     0 – 0.1816
                    0.8739         0         0              0

            EX_ac_e
  20.0000 ┤ ██▄▄
          │ ████▄▄
          │ ██████▄▄
          │ ████████▄▄
          │ ██████████▄▄
          │ ████████████
          │ ████████████
          │ ██████████████
          │ ██████████████
        0 ┤ ██████████████▄▄
          └────────────────
           0          0.8739
           BIOMASS_Ecoli_core_w_GAM
```

Without growth, all 60 carbon atoms of 10 glucose can leave as 20 acetate, a carbon yield of 2/3: the rest leaves as CO₂. The values match cobrapy's to \\(10^{-8}\\).

The solves run in parallel, warm-started: all minimizations, then all maximizations, so that each thread's consecutive solves are of neighboring points. The x fluxes are fixed up to a relative \\(10^{-9}\\), so that the ends of each axis, FVA optima themselves, stay feasible despite rounding.

## Phenotype phase planes

```rust,noplayground
let plane = model.phase_plane("EX_glc__D_e", "EX_o2_e").points(20).run()?;
let p = plane.at(0, 15);                   // first glucose value, 16th oxygen value
println!("growth {:?}, d growth / d glucose {}", p.objective, p.slopes[0]);
println!("ATP's shadow price {}", plane.shadow_price(15, "atp_c")?);
```

A phase plane (Edwards et al. 2002) is the envelope of the objective over a grid of two fluxes, usually two uptakes. At each point it gives the optimum and its duals:
- `objective`, `None` where the point is infeasible;
- `slopes`, the change of the optimum per unit of each axis flux (the reduced costs of the fixed fluxes);
- `shadow_prices`, by metabolite.

The plane's phases are the regions where the shadow prices are constant. The line of optimality, where growth is highest for each glucose uptake, is where the oxygen slope changes sign.

```text
$ fluxome plane e_coli_core.json EX_glc__D_e EX_o2_e
...
  EX_glc__D_e
     -10.0000 │   ░░░░░░░░▒▒▒▒▒▒▓▓▓▓▓▓██████▓▓▓▓▓▓▒▒▒▒░░
      -9.4989 │ · ░░░░░░░░░░▒▒▒▒▒▒▓▓▓▓▓▓████▓▓▓▓▒▒▒▒░░░░
          ...
      -0.4794 │ · · · · · · · · · · · · · · · · · · · ·
              └────────────────────────────────────────
               -60.0000                                0
                               EX_o2_e
```

Too much oxygen is infeasible (`·`): there's not enough glucose to reduce it. A 20 × 20 plane of iML1515 takes 0.6 s, against 81 s for cobrapy with GLPK.

## Minimal media

```rust,noplayground
let medium = model.minimal_medium().growth(0.1).run()?;           // least total uptake
println!("{} uptakes, {:.2} in total", medium.len(), medium.total());
let glucose = medium["EX_glc__D_e"];                             // 0 if not in the medium

let fewest = model.minimal_medium().minimize_components().run()?; // fewest uptakes
let all = model.minimal_medium().alternatives(5)?;                // up to 5 of them
```

A minimal medium is the set of uptakes that keeps the objective at least `growth` (default 0.1), chosen from the uptakes the model's bounds allow. As cobrapy's `minimal_medium`:
- by default it has the **least total uptake** flux, an LP;
- `.minimize_components()` gives the **fewest uptakes**, a MILP. Of the media with that many components, the one with the least total uptake is reported;
- `.alternatives(k)` gives up to `k` media with the fewest uptakes, each excluded from the next solves with an integer cut.

Uptakes are through exchanges (`model.exchanges()`): reactions with a single metabolite in the external compartment, excluding demands and sinks. An exchange imports in the direction that adds its metabolite. That is the negative direction for BiGG's `glc__D_e <=>`, and the positive one for `<=> glc__D_e`.

A `Medium` holds the import fluxes, all positive: `medium["EX_glc__D_e"]`, `uptake(..)?`, `iter()`, `ids()`, `total()`.

On `e_coli_core`, the least total uptake for a growth rate of 0.1 /h is aerobic. The fewest uptakes are anaerobic:

```text
$ fluxome medium e_coli_core.json
...
  growth        ≥ 0.1
  minimizes     the total uptake
  components    4
  total uptake  6.7871

  reaction      uptake
  EX_glc__D_e   2.2113   D-Glucose
  EX_nh4_e      0.5453   Ammonium
  EX_o2_e       3.6626   O2 O2
  EX_pi_e       0.3679   Phosphate

$ fluxome medium e_coli_core.json --minimize-components
...
  components    3
  total uptake  7.7443
```

The MILP has a binary indicator \\(y_j\\) per exchange, with \\(\text{import}_j \le M_j y_j\\). Its \\(M_j\\) is the most that exchange can import at the required growth, one LP each, rather than a bound such as 1000. Even so, an indicator within the solver's integrality tolerance of 0 (about \\(10^{-6}\\)) allows \\(10^{-6} M_j\\) of import that isn't counted. On iML1515 that is enough oxygen to pass for aerobic growth. fluxome checks every MILP solution for such imports. When it finds one, it compares two media: the one that counts every import, and a MILP re-solved with the uncounted components exactly off. It keeps the smaller. On iML1515 it finds the 15-component anaerobic medium that cobrapy finds, in about a second (2.7 s for cobrapy with GLPK).
