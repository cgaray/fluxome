<div class="hero">

# fluxome

<p class="tagline">Constraint-based metabolic modeling in Rust: read genome-scale models, predict fluxes, test gene deletions. Built on the pure-Rust <a href="https://github.com/cgaray/feasible">feasible</a> solver, so there is no C, no Python and no external solver to install.</p>

<div class="pills"><span>FBA</span><span>pFBA</span><span>FVA</span><span>gene deletions</span><span>flux sampling</span><span>SBML</span><span>COBRA JSON</span></div>

</div>

A metabolic model lists a cell's reactions with their stoichiometry. Flux balance analysis (FBA) assumes the cell is at steady state: every internal metabolite is made as fast as it is used. Within the capacity limits of each reaction, FBA then finds the reaction rates (*fluxes*) that maximize an objective, usually the rate of growth:

\\[ \max_v \; c^\mathsf{T} v \quad \text{subject to} \quad S v = 0,\quad \ell \le v \le u \\]

Here \\(S\\) is the stoichiometric matrix (metabolites × reactions), \\(v\\) the vector of fluxes, and \\(\ell, u\\) their bounds. Bounds encode irreversibility and nutrient availability. fluxome does this, and the analyses built on it, as a library with a small command-line tool.

```rust,noplayground
{{#include ../../crates/fluxome/examples/quickstart.rs:fba}}
```

```text
e_coli_core: 95 reactions, 72 metabolites, 137 genes
growth rate  0.8739 /h
EX_glc__D_e   -10.000 mmol/gDW/h
EX_o2_e       -21.799 mmol/gDW/h
EX_co2_e       22.810 mmol/gDW/h
EX_ac_e        -0.000 mmol/gDW/h
```

<div class="cards">
<a href="getting-started.html"><strong>Getting started</strong><span>Install, run a first FBA, read the answer.</span></a>
<a href="guide/models.html"><strong>Models</strong><span>Metabolites, reactions, genes and rules, in code.</span></a>
<a href="guide/files.html"><strong>Model files</strong><span>SBML and COBRA JSON, and what is kept.</span></a>
<a href="how-it-works/lp.html"><strong>How it works</strong><span>The LP behind each analysis.</span></a>
</div>

## What is inside

- **Model files:** COBRA JSON, read and write. SBML: read Level 2 files with COBRA notes and Level 3 files with the fbc package (versions 1–3), including gene-product associations, objectives, user-defined constraints and groups; write Level 3 fbc files as cobrapy does.
- **Analyses:** flux balance analysis, parsimonious FBA, flux variability analysis, and single and double gene or reaction deletions. Repeated solves (deletion scans, FVA) run in parallel and restart from the previous solution.
- **Models in code:** a plain `Model` type with gene-reaction rules parsed into trees, and linear constraints beyond mass balance (enzyme pools, coupling constraints).

The results match [cobrapy](https://opencobra.github.io/cobrapy/)'s reference values on BiGG's *E. coli* core model. That includes the growth rate, total pFBA flux and the set of essential genes. fluxome is the modeling core of [eflux](https://github.com/cgaray/eflux), which maps gene expression data onto flux bounds.

> **Note** fluxome is young. The [roadmap](roadmap.md) lists what comes next, and the [capability survey](design/capabilities.md) compares it with what COBRApy, the COBRA Toolbox and others offer.
