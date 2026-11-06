# Getting started

## Install

fluxome isn't on crates.io yet. It depends on the `feasible` solver by path, so check out both repositories side by side:

```sh
git clone https://github.com/cgaray/feasible glpk-rs   # fluxome expects it at ../glpk-rs
git clone https://github.com/cgaray/fluxome
cd fluxome && cargo test --release
```

To use the library from another crate, depend on it by path:

```toml
[dependencies]
fluxome = { path = "../fluxome/crates/fluxome" }
```

To get the command-line tool, install it from the checkout:

```sh
cargo install --path crates/fluxome-cli
fluxome fba model.xml
```

Or download a prebuilt binary for Linux, macOS or Windows from the GitHub releases; each comes with a `SHA256SUMS` file. fluxome needs Rust 1.88 or newer.

## A first analysis

The repository includes BiGG's [`e_coli_core`](http://bigg.ucsd.edu/models/e_coli_core), a 95-reaction model of *E. coli*'s central metabolism, in both SBML and JSON. Read it, maximize growth, and look at a few exchange fluxes:

```rust,noplayground
{{#include ../../crates/fluxome/examples/quickstart.rs:fba}}
```

Run it with `cargo run --example quickstart` from a checkout:

```text
e_coli_core: 95 reactions, 72 metabolites, 137 genes
growth rate  0.8739 /h
EX_glc__D_e   -10.000 mmol/gDW/h
EX_o2_e       -21.799 mmol/gDW/h
EX_co2_e       22.810 mmol/gDW/h
EX_ac_e        -0.000 mmol/gDW/h
```

Things to notice:

- **Analyses are methods.** `model.fba()` solves the model as it is. The others are `model.pfba()`, `model.fva()`, `model.deletions()` and `model.sample(n)`, each with a few settings before `.run()`.
- **Ids work everywhere.** `sol["EX_glc__D_e"]` is that reaction's flux, and every method that names a reaction, metabolite or gene accepts its id or its index. A mistyped id is an error that suggests the closest match: `no reaction "EX_glc_D_e" (did you mean "EX_glc__D_e"?)`.
- **Uptake is negative.** Exchange reactions are written `glc__D_e ⇌` (metabolite out of the system), so a negative flux takes the metabolite up. The model allows at most 10 mmol/gDW/h of glucose (`EX_glc__D_e` has a lower bound of −10), and the optimum uses all of it.
- **Units are a convention.** Fluxes are in mmol per gram dry weight per hour, and growth (the biomass reaction) in 1/h. fluxome doesn't check units; it solves the LP as written.
- **No solution isn't a bug.** When no flux distribution satisfies the bounds, `fba` returns an error for which `is_infeasible()` is true. That is how a lethal deletion or an impossible medium shows up (see [Flux balance analysis](guide/fba.md#when-there-is-no-solution)).

The same from the command line, which lists the fluxes that matter first:

```text
$ fluxome fba e_coli_core.xml
e_coli_core  maximize BIOMASS_Ecoli_core_w_GAM

  objective  0.8739

  reaction                       flux
  ATPS4r                      45.5140
  CYTBD                       43.5990
  NADH16                      38.5346
  EX_h2o_e                    29.1758
  ...
  EX_glc__D_e                -10.0000   uptake
  ...

  48 of 95 reactions carry flux · --all lists every one
```

## Next steps

- What a model holds, and writing one as reaction equations: [Models](guide/models.md).
- Your own model files: [Model files](guide/files.md).
- Alternative optima and the least-flux solution: [Parsimony and variability](guide/pfba-fva.md).
- The distribution of each flux, not only its range: [Flux sampling](guide/sampling.md).
- Which genes the cell can't grow without: [Gene and reaction deletions](guide/deletions.md).
