# Models

A `Model` holds compartments, metabolites, reactions and genes in lists, in the order they were added:

| List | Read | Each has |
|---|---|---|
| metabolites | `model.metabolites()` | `id`, `name`, `compartment`, `formula`, `charge`, `annotation` |
| reactions | `model.reactions()` | `id`, `name`, `metabolites`, `lower_bound`, `upper_bound`, `objective_coefficient`, `gpr`, `subsystem`, `annotation` |
| genes | `model.genes()` | `id`, `name`, `annotation` |
| constraints | `model.constraints()` | linear rows beyond mass balance ([Extra constraints](constraints.md)) |
| compartments | `model.compartments()` | `id`, `name` |

`model.maximize` is the objective's sense; models read from files maximize.

The lists are read-only slices. To change values in place, use `reactions_mut()` (and `metabolites_mut()`, `genes_mut()`, `constraints_mut()`, `compartments_mut()`):

```rust,noplayground
model.set_bounds("EX_o2_e", 0.0..)?;                 // checked: Err for lower > upper
model.reactions_mut()[j].name = "glucokinase".into();
model.rename_reaction(j, "GLK")?;                    // duplicate IDs return an error
```

Use `model.reorder_reactions((0..model.num_reactions()).rev())?` to reverse the reaction list.
Supply each ID or original index exactly once. Constraints follow their reactions.
Look up saved numeric positions again after a reorder. Metabolites, genes and
constraints have corresponding rename and reorder methods. Failed requests leave
the model unchanged.

Direct edits through mutable slices still reconcile IDs when the edit ends.
Finish a reorder before renaming multiple IDs this way. Duplicate IDs panic
when the slice guard is dropped. Use the add and remove methods to change list size.

After direct field edits, call `model.validate()?` in Rust or `model.validate()` in Python. This checks IDs, references, bounds and coefficients without solving. Readers, writers, quality checks and solver construction use the same check. Direct edits can leave invalid data in memory. Validation reports the first error without changing the model.

## Ids and indices

Everything that names an entity accepts its id or its index: `"PGK"`, a `String`, or `3`. These are the `Key` types. An unknown id is an error that names the closest one:

```rust,noplayground
let j = model.require_reaction("PGK")?;   // index, or an error
let pgk = &model.reactions()[j];
model.require_reaction("pgk")?;            // Err: no reaction "pgk" (did you mean "PGK"?)
model.reaction_index("PGK");               // Option<usize>, no error
```

`require_metabolite`, `require_gene` and `require_constraint` work the same way.

## Writing reactions as equations

`model.reaction(id, equation)` adds a reaction written the way biochemists write it. It returns a handle to set the rest:

```rust,noplayground
{{#include ../../../crates/fluxome/examples/toy.rs:build}}
```

The equation syntax:

- **Arrows** set the direction and the default bounds:

  | Arrows | Direction | Default bounds |
  |---|---|---|
  | `->`, `-->`, `=>` | forward | \\([0, 1000]\\) |
  | `<-`, `<--`, `<=` | backward | \\([-1000, 0]\\) |
  | `<=>`, `<->`, `<==>` | both ways | \\([-1000, 1000]\\) |

- **Terms** are joined by ` + ` (with spaces) and may start with a coefficient: `2 h2o`. A metabolite that appears on both sides nets out.
- **Empty sides** are fine: `-> glc__D_e` takes up glucose, and `biomass ->` removes biomass.
- **New metabolites** are added. Write `glc__D[e]` for metabolite `glc__D_e` in compartment `e`; that is the BiGG convention, and the compartment is created if needed. If the model already has a metabolite with the id `glc__D[e]`, as COBRA Toolbox and RAVEN models do, that metabolite is used instead. A plain id such as `atp_c` gets its compartment from the suffix if the model has a compartment `c`.

The handle (`ReactionMut`) chains:

| Method | Sets |
|---|---|
| `.bounds(range)` | both bounds: `0.0..=10.0`, `..=5.0`, `-1000.0..`, `8.39` (fixed), or `(lower, upper)` |
| `.lower(x)`, `.upper(x)` | one bound |
| `.rule("g1 or g2")?` | the gene rule (fallible: the rule is parsed) |
| `.name(..)`, `.subsystem(..)` | descriptions |
| `.objective(c)` | the objective coefficient |
| `.index()` | gives the reaction's index |

`model.reaction_mut("PGK")?` gives the same handle for an existing reaction. `model.equation("PGK")?` writes a reaction back as an equation.

For full control, for example to set annotations, build a `Reaction` value and pass it to `add_reaction`. It takes `(metabolite index, coefficient)` pairs. Repeated metabolites are summed, as SBML specifies, and zero coefficients are dropped. A duplicate id, unknown index or invalid bounds are rejected.

Two helpers describe a reaction's shape:

- `is_reversible()`: its bounds allow both directions (`lower_bound < 0 < upper_bound`). The bounds decide, not a separate flag.
- `is_boundary()`: it has a single metabolite. That is the usual form of exchange, demand and sink reactions.

## Objective

```rust,noplayground
model.maximize("BIOMASS_Ecoli_core_w_GAM")?;
model.minimize("EX_glc__D_e")?;                                  // the most glucose uptake
model.set_objective([("ATPM", 1.0), ("EX_o2_e", 0.1)], true)?;   // a weighted sum, maximized
```

Each reaction stores its `objective_coefficient`, and `model.maximize` stores the sense.

## Gene-reaction rules

A rule says which genes a reaction needs: `g1 or g2` for isozymes (either one suffices), `g3 and g4` for a complex (both are needed). Set one with `.rule(..)` on a reaction handle, or `model.set_gene_rule("PGK", "b2926")?`. Genes the model doesn't have are added. The syntax is the one COBRA models use:

- `and` and `or` in any case, or `&`, `|`, `&&` and `||`;
- parentheses, with `and` binding tighter than `or`: `a or b and c` is `a or (b and c)`;
- an empty rule, which means the reaction doesn't depend on any gene.

`not` is rejected, since no model format can represent it. A rule is stored as a `gpr::Gpr` tree over gene indices, and `model.gene_rule(j)` writes it back as text. There are two ways to evaluate one:

- **Boolean**, for deletions: `model.reactions_disabled_by(&genes)` lists the reactions whose rules fail without those genes. Reactions without a rule are never disabled.
- **Numeric**, for expression data: `gpr.eval(&value, and_op, or_op)` combines per-gene values. E-Flux uses `f64::min` for `and` (a complex is limited by its scarcest subunit) and `+` for `or` (isozymes add up). A gene for which `value` returns `None` is left out of its `and`/`or`. [Gene expression](expression.md) builds on this.

## Annotations

Metabolites, reactions and genes have an `annotation` map from namespace to ids, for example `"kegg.compound" => ["C00031"]`. The SBML reader fills it from MIRIAM cross-references and stores SBO terms under `"sbo"`; COBRA JSON stores it as is. fluxome doesn't interpret annotations yet; model quality checks will ([Roadmap](../roadmap.md)).
