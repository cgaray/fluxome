# Python

The `fluxome` Python package wraps the Rust library: the same models, analyses and solvers, behind an API that cobrapy users will find familiar. The analyses run in Rust, release the GIL while they solve, and use every core.

```python
import fluxome

model = fluxome.read("e_coli_core.xml")
sol = model.fba()
print(sol.objective, sol["EX_glc__D_e"])
```

## Install

```sh
pip install fluxome          # Python 3.9 or newer
```

The wheels on PyPI use the default solver. To build from a checkout instead, use [maturin](https://www.maturin.rs). It needs Rust 1.88 or newer:

```sh
python -m venv .venv && . .venv/bin/activate
pip install maturin
maturin develop --release -m crates/fluxome-py/Cargo.toml   # build and install into the venv
```

`maturin build --release -m crates/fluxome-py/Cargo.toml` builds a wheel instead (in `target/wheels`), to install elsewhere with `pip install`. The wheel uses Python's stable ABI, so one wheel works on every Python from 3.9 on.

fluxome needs no other Python package. numpy and pandas are optional: `to_numpy()` and `to_pandas()` import them when called. To build with the [HiGHS or GLPK solvers](guide/solvers.md), add `--features python,highs` or `--features python,glpk` (the `python` feature has to be named too, since `--features` replaces the one `pyproject.toml` sets).

## A first analysis

The same analysis as in [Getting started](getting-started.md#a-first-analysis): read `e_coli_core`, maximize growth, and look at a few exchange fluxes.

```python
import fluxome

model = fluxome.read("crates/fluxome/tests/data/e_coli_core.xml")
print(model)

sol = model.fba()
print(f"growth rate  {sol.objective:.4f} /h")
for rid in ["EX_glc__D_e", "EX_o2_e", "EX_co2_e", "EX_ac_e"]:
    print(f"{rid:<12} {sol[rid]:>9.3f} mmol/gDW/h")
```

```text
<Model e_coli_core: 95 reactions, 72 metabolites, 137 genes>
growth rate  0.8739 /h
EX_glc__D_e    -10.000 mmol/gDW/h
EX_o2_e        -21.799 mmol/gDW/h
EX_co2_e        22.810 mmol/gDW/h
EX_ac_e         -0.000 mmol/gDW/h
```

A few more analyses:

```python
ranges = model.fva(["PGI", "PFK"], fraction=0.9)      # {id: (min, max)}
for rid, (lo, hi) in ranges.items():
    print(f"{rid} [{lo:.2f}, {hi:.2f}]")               # PGI [-14.30, 9.84] ...

essential = sorted(d.id for d in model.deletions().lethal())
# ['b0720', 'b1136', 'b1779', 'b2415', 'b2416', 'b2779', 'b2926']

with model:                                           # changes are undone on exit
    model.reactions["EX_o2_e"].lower_bound = 0         # no oxygen
    print(model.fba().objective)                       # 0.2117

samples = model.sample(1000, fraction=0.9)
print(f"PGI {samples.mean('PGI'):.2f} ± {samples.std('PGI'):.2f}")
print(model.summary())                                 # uptakes and secretions
```

## Models

`fluxome.read(path)` reads COBRA JSON (`.json`), SBML (`.xml`, `.sbml`) or COBRA Toolbox MAT-files (`.mat`), each optionally gzipped (`.xml.gz`); problems found in an SBML or MAT file are issued as `UserWarning`s. `model.write(path)` writes any of the three, again by extension. `fluxome.Model("toy")` is an empty model.

`model.reactions`, `model.metabolites` and `model.genes` are views of the model, indexed by id or position:

```python
r = model.reactions["PGK"]          # or model.reactions[0], model.reactions.get_by_id("PGK")
r.equation                           # '3pg_c + atp_c <=> 13dpg_c + adp_c'
r.metabolites                        # {'3pg_c': -1.0, 'atp_c': -1.0, '13dpg_c': 1.0, 'adp_c': 1.0}
r.bounds, r.gene_rule, r.subsystem   # ((-1000.0, 1000.0), 'b2926', 'Glycolysis/Gluconeogenesis')
"PGK" in model.reactions, len(model.reactions), model.reactions.ids()
```

A `Reaction` (likewise `Metabolite` and `Gene`) is a handle into its model: reading a property reads the model, and setting one changes it. `lower_bound`, `upper_bound`, `bounds`, `gene_rule`, `name`, `subsystem` and `objective_coefficient` can be set; `r.knock_out()` sets the bounds to zero. `annotation` and `notes` are dicts shaped as in cobrapy (`{"ec-code": ["2.7.2.3"], "sbo": "SBO:0000176"}`, `{"original_bigg_ids": ["PGK"]}`). Each read gives a copy, so change them by assigning a whole dict: `r.notes = {**r.notes, "source": "manual"}`. Bounds are checked: `lower_bound` above `upper_bound` raises `ValueError`.

Add reactions as equations, as in Rust's `Model::reaction`. Missing metabolites are added, and the arrow sets the default bounds (`->` is `(0, 1000)`, `<=>` is `(-1000, 1000)`):

```python
toy = fluxome.Model("toy")
toy.add_reaction("uptake", "-> A", bounds=(0, 10))
toy.add_reaction("convert", "2 A <=> B", rule="g1 or g2")
toy.add_reaction("export", "B ->")
toy.objective = "export"            # or {"export": 1.0}, or a Reaction
toy.fba().objective                  # 5.0
```

`model.objective` reads the objective as `{id: coefficient}`; `model.objective_direction` is `"max"` or `"min"`.

`model.remove_reactions(["ENO", "PGM"])` removes reactions; metabolites and genes stay. `model.exchanges` lists the exchange reactions' ids: the boundary reactions of the external compartment, without demands and sinks.

`with model:` undoes every change made inside the block, including added and removed reactions, as in cobrapy. `model.copy()` is an independent copy; `model.without_genes([...])` and `model.without_reactions([...])` are copies with those genes or reactions blocked.

## Analyses

Each analysis is a method. The Rust builder settings are keyword arguments, and every analysis that solves LPs takes `solver="feasible"` or `solver="highs"`.

| Python | Rust | Returns |
|---|---|---|
| `model.fba()` | `model.fba()?` | `Solution` |
| `model.pfba(fraction=1.0)` | `model.pfba().fraction(..).run()?` | `Solution` |
| `model.fva(reactions=None, fraction=1.0, loopless=False)` | `model.fva().reactions(..).fraction(..).loopless().run()?` | `FvaResult` |
| `model.optknock(target, max_knockouts=1, min_growth=0.0)` | `model.optknock(target).max_knockouts(k).run()?` | `dict` |
| `fluxome.steadycom({"a": m1, "b": m2})` | `Community::new([("a", &m1), ("b", &m2)])?.steadycom().run()?` | `dict` |
| `model.fastcc()`, `model.fastcore(core)` | `model.fastcc().run()?`, `model.fastcore(core).run()?` | `list[str]` of reaction ids |
| `model.deletions(genes=None, reactions=False, pairs=False, method="fba")` | `model.deletions().only(..).reactions().pairs().moma().run()?` | `DeletionResult` |
| `model.sample(n, thinning=100, seed=0, fraction=None)` | `model.sample(n).thinning(..).seed(..).fraction(..).run()?` | `Samples` |
| `model.moma(reference)`, `model.room(reference, delta=0.03, epsilon=0.001, linear=False)` | `model.moma(&wt).run()?`, `model.room(&wt)...run()?` | `Solution` |
| `model.remove_loops(solution)` | `model.remove_loops(&sol)?` | `Solution` |
| `model.summary(solution=None)` | `model.summary(&sol)` | `Summary` (pFBA's if no solution) |
| `model.check(flux=True)` | `model.check().flux(..).run()?` | `QualityReport` |
| `model.eflux(expr, normalize="max", pfba=False)` | `model.eflux(&expr).normalize(..).pfba(..).run()?` | `Solution` |
| `model.gimme(expr, threshold=None, fraction=0.9)` | `model.gimme(&expr).threshold(..).fraction(..).run()?` | `GimmeResult` |
| `model.imat(expr, low=None, high=None, epsilon=1.0)` | `model.imat(&expr).low(..).high(..).epsilon(..).run()?` | `ImatResult` |
| `model.envelope(target, x=None, points=20, carbon_sources=None)` | `model.envelope(t).x(..).points(..).carbon_sources(..).run()?` | `EnvelopeResult` |
| `model.phase_plane(x, y, points=20)` | `model.phase_plane(x, y).points(..).run()?` | `PhasePlaneResult` |
| `model.minimal_medium(growth=0.1, minimize_components=False, alternatives=None)` | `model.minimal_medium().growth(..).minimize_components().run()?`, `.alternatives(k)?` | `Medium`, or a list of them with `alternatives` |
| `model.gapfill(universal, growth=None, alternatives=1, exchanges=False)` | `model.gapfill(&universal).growth(..).alternatives(..).exchanges(..).run()?` | a list of lists of reaction ids |
| `model.dfba(metabolites, uptake=None, biomass=0.01, step=0.1, until=10.0)` | `model.dfba().metabolite(..).uptake(..).biomass(..).step(..).until(..).run()?` | `DfbaResult` |

`deletions` deletes genes by default; `genes=[...]` limits the scan to some, and `reactions=True` deletes reactions instead (or `reactions=[...]` some reactions). `method="moma"` or `"room"` predicts each mutant with [linear MOMA or ROOM](guide/deletions.md).

### Gene expression

[E-Flux, GIMME and iMAT](guide/expression.md) take expression data as a `fluxome.Expression`, a dict of gene id to value, or a pandas `Series`:

```python
expr = fluxome.Expression.read("expression.tsv")   # or Expression({"b0001": 4.2, ...}), Expression(series)
expr.coverage(model)                               # {'matched': ..., 'unknown': [...], 'missing': [...]}

sol = model.eflux(expr, normalize="p95")           # "max" (default), a percentile, or a number
gimme = model.gimme(expr, threshold=40, fraction=0.9)
gimme.inconsistency, gimme.used_below              # score, {id: flux} below the threshold
imat = model.imat(expr, low=20, high=80)
imat.score, imat.active, imat.inactive             # calls the fluxes agree with
```

`None` and NaN values leave a gene without data. Rules combine genes with `and_="min"` and `or_="sum"`; each takes `"min"`, `"max"` or `"sum"`. `GimmeResult` and `ImatResult` hold the `.solution`, and `result["PGI"]` is a flux.

### Envelopes, media, gap-filling and dynamic FBA

```python
env = model.envelope("EX_ac_e", points=20)                # acetate against growth
env.to_pandas()                                            # BIOMASS_Ecoli_core_w_GAM, min, max, carbon_yield_min, carbon_yield_max
for p in model.envelope("EX_ac_e", x=["EX_glc__D_e"]):     # against glucose uptake
    print(p.x[0], p.min, p.max)

plane = model.phase_plane("EX_glc__D_e", "EX_o2_e", points=20)
plane.to_numpy()                                           # 20 x 20 growth rates, NaN where infeasible

medium = model.minimal_medium(growth=0.1)                  # {exchange id: uptake}, medium.total
model.minimal_medium(minimize_components=True)             # fewest uptakes (a MILP)

fills = draft.gapfill(universal, growth=0.05, alternatives=3)   # [['BYPASS'], ['ENO', 'PGM'], ...]

run = model.dfba({"EX_glc__D_e": 15.0, "EX_ac_e": 0.0}, uptake={"EX_glc__D_e": (10.0, 0.015)},
                 step=0.05, until=16.0)
run.to_pandas().plot()                                     # biomass, growth and concentrations over time
```

See [Envelopes and media](guide/envelopes.md), [Quality](guide/quality.md) for gap-filling, and [Dynamic FBA](guide/dfba.md).

## Results

| Result | Gives |
|---|---|
| `Solution` | `.objective`; `sol["PGK"]` (a flux); `.fluxes`, `.shadow_prices`, `.reduced_costs` as dicts; `.total_flux`; `.to_pandas()` (a `Series`). It is a mapping from reaction id to flux, so `dict(sol)` works. |
| `FvaResult` | a mapping from reaction id to `(min, max)`: `r["PGI"]`, `r.items()`, `r.to_dict()`; `.optimum`; `.to_pandas()` (columns `minimum`, `maximum`, as cobrapy). |
| `DeletionResult` | `.wild_type`; `res["b1779"]` or, for pairs, `res["b3916", "b1723"]`, a `Deletion` with `.ids`, `.objective` (`None` if infeasible) and `.relative`; `.lethal(threshold=0.01)`; `.to_dict()`; `.to_pandas()`. |
| `Samples` | a samples × reactions matrix: `.to_numpy()` (or `numpy.asarray(samples)`), `.to_pandas()` (one column per reaction, as cobrapy), `.tolist()`; `s["PGK"]` (a list), `s.mean("PGK")`, `s.std(..)`, `s.quantile(.., q)`. |
| `QualityReport` | `.score`; `report["mass_balance"]`, a `Finding` with `.verdict`, `.score`, `.summary`, `.items`; `print(report)` for a table. |
| `GimmeResult` | `.solution`, `.objective`, `.inconsistency`, `.threshold`, `.used_below` (`{id: flux}`); `r["PGI"]` (a flux). |
| `ImatResult` | `.solution`; `.high`, `.low`, `.active`, `.inactive` (lists of ids); `.score`; `.thresholds` (`(low, high)`); `r["PGI"]`. |
| `EnvelopeResult` | a list of `EnvelopePoint`s (`.x`, `.min`, `.max`, `.carbon_yield_min`, `.carbon_yield_max`; `None` where infeasible): `env[0]`, `for p in env`; `.target`, `.x`, `.carbon_sources`, `.axis(id)`; `.to_pandas()`. |
| `PhasePlaneResult` | a list of `PhasePoint`s (`.x`, `.objective`, `.slopes`, `.shadow_prices`), the second axis varying fastest; `.at(i, j)`, `.axis(k)`; `.to_numpy()` (the objective as a 2-D grid), `.to_pandas()`. |
| `Medium` | a mapping from exchange id to uptake, in model order: `m["EX_glc__D_e"]` (0 for an exchange outside the medium), `list(m)`, `m.items()`; `.total`; `.to_pandas()` (a `Series`). |
| `DfbaResult` | `.times`, `.biomass`, `.growth` (lists), `.concentrations` (`{exchange id: list}`); `.to_pandas()` (indexed by `time`). |

## Errors

| Error | Raises |
|---|---|
| unknown id | `KeyError`, with the closest id: `no reaction "EX_glc_D_e" (did you mean "EX_glc__D_e"?)` |
| no feasible flux | `fluxome.Infeasible` |
| unbounded objective | `fluxome.Unbounded` |
| other solver failures, unknown solver | `fluxome.SolverError` (the base class of the two above) |
| missing file | `FileNotFoundError` |
| other file I/O errors | `OSError` or a subclass |
| bad equation, rule, bounds or fraction | `ValueError` |

For file I/O errors, use `exc.filename` for the path and `exc.errno` for the error number when available.

```python
try:
    model.fba()
except fluxome.Infeasible:
    print("no growth on this medium")
```

## Threads

Every analysis releases the GIL while it solves, so other Python threads keep running, and FVA, deletion scans and sampling use all cores. Analyses of one model can run in several threads at once. Changing a model (a bound, the objective) while another thread analyzes it raises `RuntimeError` ("already borrowed"); give each thread its own `model.copy()` instead.

## Performance

`crates/fluxome-py/bench/bench_cobra.py` times the same steps in fluxome and cobrapy (with GLPK), in one Python process, and checks that the answers agree. On an 18-core Apple Silicon machine, best of 5 runs (FVA and deletions on iML1515: one run):

| model | step | fluxome | cobrapy | cobrapy, 18 processes | speedup |
|---|---|---:|---:|---:|---:|
| e_coli_core | read (JSON) | 0.7 ms | 14.1 ms | | 20x |
| e_coli_core | FBA | 0.3 ms | 0.3 ms | | 1x |
| e_coli_core | FVA (all reactions) | 1.8 ms | 23.5 ms | 4.51 s | 13x |
| e_coli_core | single gene deletions | 2.8 ms | 45.5 ms | 3.52 s | 16x |
| iML1515 | read (JSON) | 24.8 ms | 1.29 s | | 52x |
| iML1515 | FBA (repeated) | 1.2 ms | 19.3 ms | | 16x |
| iML1515 | FVA (all reactions) | 1.12 s | 54.31 s | 63.56 s | 48x |
| iML1515 | single gene deletions | 527 ms | 18.55 s | 21.05 s | 35x |

Both find the same objectives, the same total FVA range width (1989.9 and 80032.1), and the same lethal genes (7 and 196). Speedups compare with cobrapy's faster setting; on these models, cobrapy's worker processes cost more to start than they save.

Like cobrapy's `optimize()`, `model.fba()` keeps its LP between calls. Changes to bounds and the objective are applied to the kept LP, which re-solves from the last optimum. Any other change, such as a new reaction, rebuilds it. The first FBA of iML1515 takes about 60 ms; each later one, about 1 ms. FVA, deletion scans and sampling keep their own LPs and warm-start between solves.

## From cobrapy

| cobrapy | fluxome |
|---|---|
| `cobra.io.read_sbml_model(p)`, `load_json_model(p)`, `load_matlab_model(p)` | `fluxome.read(p)` |
| `cobra.io.write_sbml_model(m, p)`, `save_json_model(m, p)`, `save_matlab_model(m, p)` | `model.write(p)` |
| `model.reactions.get_by_id("PGK")` | `model.reactions["PGK"]` (`get_by_id` works too) |
| `rxn.reaction` | `rxn.equation` (`rxn.reaction` works too) |
| `rxn.gene_reaction_rule` | `rxn.gene_rule` (`gene_reaction_rule` works too) |
| `rxn.bounds = (-10, 10)`, `rxn.knock_out()` | the same |
| `model.add_reactions([Reaction(...)])` + `rxn.build_reaction_from_string(..)` | `model.add_reaction("PGK", "3pg_c + atp_c <=> 13dpg_c + adp_c", bounds=.., rule=..)` |
| `model.remove_reactions([...])` | the same (ids or `Reaction`s) |
| `model.exchanges` | `model.exchanges` (ids) |
| `model.objective = "ATPM"` | the same |
| `model.optimize()`, `model.slim_optimize()` | `model.fba()` (`optimize()` works too), `model.fba().objective` |
| `solution.objective_value` | `sol.objective` |
| `solution.fluxes["PGK"]` | `sol["PGK"]`, or `sol.to_pandas()["PGK"]` |
| `cobra.flux_analysis.pfba(model)` | `model.pfba()` |
| `flux_variability_analysis(model, fraction_of_optimum=0.9)` | `model.fva(fraction=0.9)`, `.to_pandas()` for the same `DataFrame` |
| `flux_variability_analysis(model, loopless=True)` | `model.fva(loopless=True)` (exact) |
| `single_gene_deletion(model)` | `model.deletions()` |
| `double_gene_deletion(model, genes)` | `model.deletions(genes, pairs=True)` |
| `single_reaction_deletion(model)` | `model.deletions(reactions=True)` |
| `single_gene_deletion(model, method="linear moma")` | `model.deletions(method="moma")` |
| `moma(mutant, solution=pfba(model), linear=True)` | `mutant.moma(model.pfba())` |
| `room(mutant, solution=..)` | `mutant.room(model.pfba())` |
| `cobra.sampling.sample(model, 1000)` | `model.sample(1000).to_pandas()` |
| `loopless_solution(model)` | `model.remove_loops(model.fba())` |
| `production_envelope(model, ["EX_glc__D_e"], objective="EX_ac_e", points=20)` | `model.envelope("EX_ac_e", x=["EX_glc__D_e"]).to_pandas()` |
| `minimal_medium(model, 0.1)` | `model.minimal_medium(growth=0.1).to_pandas()` |
| `minimal_medium(model, 0.1, minimize_components=5)` | `model.minimal_medium(growth=0.1, alternatives=5)` |
| `gapfill(model, universal, lower_bound=0.05, iterations=3)` | `model.gapfill(universal, growth=0.05, alternatives=3)` (`exchange_reactions=True`: `exchanges=True`) |
| `with model: ...` | the same |
| `model.summary()` | `print(model.summary())` |
| `model.copy()`, `cobra.manipulation.knock_out_model_genes` | `model.copy()`, `model.without_genes([...])` |
| `cobra.exceptions.Infeasible` | `fluxome.Infeasible` |

What isn't there yet: removing metabolites or genes, `Reaction` and `Metabolite` objects outside a model, setting the medium (`model.medium = {...}`), and annotations from Python.
