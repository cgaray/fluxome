# Extra constraints

Mass balance and flux bounds aren't always enough. A shared enzyme pool, a coupling between reactions, or a measured ratio of fluxes are linear constraints over several fluxes:

\\[ \ell_k \le \sum_j a_{kj} v_j \le u_k \\]

Add one with `constrain`, giving its id, its terms by reaction, and its bounds as a range:

```rust,noplayground
model.constrain("pool", [("PGK", -1.0), ("PYK", 1.0)], ..=12.0)?;
model.constrain("split", [("PGI", 1.0), ("G6PDH2r", -2.0)], 0.0)?;   // PGI = 2 G6PDH2r
```

The terms are summed per reaction, and zero coefficients are dropped. A duplicate id, an unknown reaction or invalid bounds are an error. Every analysis respects a model's constraints, because they are rows of its LP. Each constraint is stored as a `Constraint` (`id`, `name`, `reactions`, `lower_bound`, `upper_bound`) in `model.constraints`.

## An example

In the FBA optimum of `e_coli_core`, the two ATP-producing steps of lower glycolysis together carry 17.8 mmol/gDW/h:
- phosphoglycerate kinase (PGK), which runs backwards in glycolysis;
- pyruvate kinase (PYK).

Cap them at 12:

```rust,noplayground
{{#include ../../../crates/fluxome/examples/scan.rs:constraint}}
```

```text
PGK + PYK  17.78 -> 12.00
growth     0.8739 -> 0.8430
dual of the budget  0.0161
```

The cell reroutes and loses 3.5% of its growth. The dual says that one more unit of budget would be worth about 0.016 /h of growth, for small changes.

Constraints of this kind include:
- **Enzyme pools** (sMOMENT, GECKO light): \\(\sum_j (\mathrm{MW}_j / k_{\mathrm{cat},j}) \lvert v_j \rvert \le P\\) for a total protein budget \\(P\\). Each reversible reaction is split into two directions first.
- **Coupling constraints**, as in the COBRA Toolbox's `C v ≤ d`, used by community and whole-body models.
- **Measured ratios**, e.g. a split \\(v_1 - 0.3\, v_2 = 0\\) from isotope labeling.

## In files

**COBRA JSON.** fluxome keeps constraints in a top-level list. `null` stands for an infinite bound, and a missing bound is infinite too:

```json
"constraints": [
  {
    "id": "atp_budget",
    "reactions": { "PGK": -1.0, "PYK": 1.0 },
    "lower_bound": null,
    "upper_bound": 12.0
  }
]
```

Other COBRA JSON readers ignore the list.

**SBML.** The fbc package's version 3 has `userDefinedConstraint`s, which fluxome reads as constraints. Their bounds and coefficients may be numbers or ids of parameters. A constraint with a quadratic term, or with a variable that isn't a reaction, is skipped with a warning. `write_sbml` writes a model's constraints this way, with bounds and coefficients as parameters, and switches the file to fbc version 3 only when there are constraints.

> **Note** The element and attribute names follow libSBML's fbc v3 classes (`userDefinedConstraint`, `userDefinedConstraintComponent` with `coefficient`, `variable` and `variableType`). libSBML 5.21 reads and validates the files fluxome writes, but they haven't been checked against an fbc v3 file from another tool.
