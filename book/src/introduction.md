<div class="hero">

# fluxome

<p class="tagline">Constraint-based metabolic modeling in Rust: read genome-scale models, predict fluxes, test gene deletions. Built on the pure-Rust <a href="https://github.com/cgaray/feasible">feasible</a> solver, so there is no C, no Python and no external solver to install, and it is <a href="performance.html">10–200× faster than cobrapy</a> on the analyses that solve many LPs. Use it from Rust, the command line, or Python, or <a href="../">try it in your browser</a>.</p>

<div class="pills"><span>FBA</span><span>pFBA</span><span>FVA</span><span>deletions</span><span>MOMA</span><span>ROOM</span><span>sampling</span><span>E-Flux</span><span>GIMME</span><span>iMAT</span><span>gap-filling</span><span>dFBA</span><span>quality checks</span><span>SBML</span><span>COBRA JSON</span><span>MATLAB</span><span>Python</span></div>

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
<a href="python.html"><strong>Python</strong><span>The same library from Python, for cobrapy users.</span></a>
<a href="performance.html"><strong>Performance</strong><span>Measured against cobrapy, and why it is faster.</span></a>
</div>

## What is inside

- **Model files:**
  - SBML: read Level 2 (COBRA notes) and Level 3 fbc v1–v3 with groups; write Level 3 fbc.
  - COBRA JSON and COBRA Toolbox `.mat`, read and write.
- **Analyses:**
  - FBA, pFBA and FVA, with loop removal and exchange summaries;
  - flux sampling;
  - single and double deletions, predicted with FBA, linear MOMA or ROOM;
  - production envelopes, phase planes and minimal media;
  - gap-filling and dynamic FBA;
  - gene-expression integration: E-Flux, GIMME and iMAT.
- **Model quality:** memote-style checks, from mass balance to energy-generating cycles, with a score.
- **Speed:** repeated solves warm-start and run in parallel. Analyses skip the LPs whose answer is already known: FVA bounds already reached, and deletions that touch no active reaction. See [Performance](performance.html).
- **Solvers:** feasible by default, HiGHS optionally, or any LP solver behind a small trait.
- **Models in code:** a plain `Model` type, reactions written as equations, gene-reaction rules parsed into trees, and linear constraints beyond mass balance.

The results match [cobrapy](https://opencobra.github.io/cobrapy/)'s reference values on BiGG's *E. coli* core model. That includes the growth rate, total pFBA flux and the set of essential genes. fluxome is the modeling core of [eflux](https://github.com/cgaray/eflux), which maps gene expression data onto flux bounds.

> **Note** fluxome is young. The [roadmap](roadmap.md) lists what comes next, and the [capability survey](design/capabilities.md) compares it with what COBRApy, the COBRA Toolbox and others offer.
