# Capability survey: what a constraint-based modeling platform supports

Research summary (2026-11) of COBRApy, COBRA Toolbox, RAVEN, COBRA.jl/COBREXA, MEWpy, cameo, memote, optlang and recent tools, written to plan fluxome.

**Verification.** Items marked **[unverified]** come from background knowledge and were not confirmed against a source.

**Key sources:**
- COBRApy docs and `src/cobra/io/sbml.py`
- memote `src/memote/suite/` (test config and modules)
- GECKO 3 (Nat. Protoc. 2024, doi:10.1038/s41596-023-00931-7)
- COBREXA 2 (PMC11842047)
- FROG / BioModels curation (https://biomodels.org/curation/fbc; bioRxiv 10.1101/2024.09.24.614797)
- dingo (bioRxiv 10.1101/2023.06.18.545486)
- MEWpy (GitHub BioSystemsUM/MEWpy)
- SBML fbc v3 (J. Integr. Bioinform., doi:10.1515/jib-2026-0006)

## 1. SBML

| Dialect | FBA data encoding | Seen in |
|---|---|---|
| L2 "COBRA notes" | Bounds and objective: `kineticLaw` parameters `LOWER_BOUND`, `UPPER_BOUND`, `OBJECTIVE_COEFFICIENT`. Rules: notes `GENE_ASSOCIATION:`, also written `GENE ASSOCIATION`. Notes also hold `FORMULA`, `CHARGE`, `SUBSYSTEM`. Charge: the `charge` attribute (L2V1 only). | old BioModels, old COBRA Toolbox exports |
| L3 + fbc v1 | `fbc:listOfFluxBounds` (operation lessEqual/greaterEqual/equal), `fbc:listOfObjectives`, species `fbc:charge`/`fbc:chemicalFormula` | a few 2013–15 models |
| L3 + fbc v2 (de facto standard) | `fbc:strict`. Bounds: reaction `fbc:lower/upperFluxBound` → ids of constant global parameters. Genes: `fbc:listOfGeneProducts`; rules as a `geneProductAssociation` tree (`and`/`or`/`geneProductRef`). Objectives: `listOfObjectives` with `activeObjective`, `type`, `fluxObjective`. | BiGG, Human-GEM, Yeast-GEM, most current exports |
| fbc v3 | Backward compatible with v2. Adds `listOfUserDefinedConstraints`: rows outside S, which may be quadratic. Adds key-value-pair annotations. **[element names unverified]** | rare so far |
| groups | `groups:group kind="partonomy"`, with members by idRef. This is how subsystems are stored in L3. | BiGG/cobrapy, Human-GEM |

**Strict-mode semantics (fbc v2):**
- Every reaction has both bounds, given as constant parameters.
- lb ≤ ub, and lb ≠ +INF.
- No InitialAssignments or Rules on bounds or stoichiometry.

Non-strict files may set bounds through `initialAssignment` MathML. Evaluate constant arithmetic and reject anything else. **[rule list from memory]**

**Interop pitfalls:**
- **Prefixes.** cobrapy strips `R_`/`M_`/`G_` on read and adds them back on write. Ids without the prefix are left alone, so round trips can be asymmetric.
- **Escapes.** cobrapy decodes `__NN__` (decimal character codes). `.` in gene ids becomes `__SBML_DOT__`. BiGG's `glc__D` survives only because decoding requires digits. Older tools use `_DASH_`, `_LPAREN_` and similar tokens **[unverified]**.
- **Compartments.** Suffixes vary (`_c`, `[c]`, `_c0`). The `compartment` attribute, not the suffix, is authoritative.
- **Unbounded.** Tools write ±1000 or ±INF. Don't treat 1000 as infinite unless asked.
- **Boundary species.** They must leave S. cobrapy adds `EX_` reactions for them and writes `boundaryCondition=false`, so the flag is lost on round trip.
- **Reversibility.** The `reversible` attribute often contradicts the bounds. Treat the bounds as authoritative and warn.
- **MAT.** COBRA Toolbox v3 adds coupling constraints `C`, `d`, `dsense`. AGORA, community and whole-body models need them, so fluxome needs general linear rows beyond S·v = b.
- **Validation.** libSBML's consistency rules aren't available in pure Rust. Implement the FBA-relevant subset: unique and valid SIds, references resolve, strict-mode rules, numeric stoichiometry.

Other formats: RAVEN/standard-GEM YAML (Human-GEM's master format; it differs from cobrapy YAML), MAT, the RAVEN Excel template.

## 2. Model QC (memote and friends)

**memote scoring.** Scored sections and weights:
- consistency ×3 (within it, stoichiometric consistency ×3);
- annotation of metabolites, reactions and genes ×1 each;
- SBO ×2.

The exact metric-to-score formula is **[unverified]**.

| Check | Math |
|---|---|
| Stoichiometric consistency: is there m ≥ 1 with Sᵀm = 0 over internal reactions? (Gevorgyan 2008) | LP |
| Unconserved metabolites, minimal inconsistent sets | MILP |
| Mass / charge balance per reaction | formula parsing |
| Erroneous energy-generating cycles (Fritzemeier 2017): close exchanges, add a dissipation reaction per energy couple (ATP, GTP, NAD(P)H, proton gradient, …), maximize | LP per couple |
| Blocked reactions, stoichiometrically balanced cycles (FVA with boundaries closed), metabolites not producible / not consumable | FVA (LP) |
| Orphan / dead-end / disconnected metabolites, duplicate reactions, reactions with identical genes | structural |
| Unbounded flux fraction under default medium (threshold ≤ 0.1) | FVA |
| Biomass: components sum to 1 g/mmol (0.999–1.000001, needs all formulas); growth in default and open media; each precursor producible (excluding ATP and H₂O); growth faster than 2.81 h⁻¹ is flagged; GAM/NGAM present | MW arithmetic, LP per precursor |
| Matrix conditioning: coefficient ratio, rank, conservation relations, degrees of freedom | sparse rank (QR/SVD) |
| Annotation coverage per namespace, MIRIAM id regexes, SBO terms per class | string checks; needs a namespace pattern table |
| Experimental: growth and essentiality vs. data (confusion matrix) | knockouts |

**Other QC tools:**
- **COBRA Toolbox:** `verifyModel` **[flag names unverified]**, `checkMassChargeBalance`, `findStoichConsistentSubset`, `fastcc`, `gapFind` (MILP).
- **RAVEN:** `checkModelStruct`, `gapReport` **[unverified]**.
- **cobrapy:** `find_blocked_reactions`, `check_mass_balance`, `validate_sbml_model`.
- **FROG reports** (BioModels curation since ~2024): standardized objective, FVA, single gene and single reaction deletion outputs, reproduced with a different tool. Emitting and comparing FROG output gives cross-validation against cobrapy cheaply.

## 3. Analyses

LP = linear program, MILP = mixed-integer LP, QP = quadratic. ✓ = solvable with feasible; ≈ = via an LP/MILP reformulation.

| Capability | Math | feasible | Priority |
|---|---|---|---|
| FBA, pFBA (L1), FVA, single/double deletions | LP | ✓ | **done** |
| Loop removal from a solution (CycleFreeFlux / `loopless_solution`) | LP | ✓ | must |
| Essentiality vs. experimental data | LPs | ✓ | must |
| Geometric FBA | LP sequence | ✓ | should |
| Loopless FBA (ll-FBA) | MILP (big-M on internal null space) | ✓ | should |
| Production envelope / phenotype phase plane | LP grid | ✓ | should |
| Minimal medium | LP (min flux) / MILP (min count) | ✓ | should |
| MOMA | QP | ≈ linear MOMA (L1, LP) | should (linear) |
| ROOM | MILP | ✓ | should |
| Flux sampling: OptGP/ACHR; CHRR (needs rounding) | LP warm-up + linear algebra | ✓ | should / later |
| Gap-filling | MILP (cobrapy), LP (fastGapFill) | ✓ | should |
| FASTCORE / fastcc | LP sequence | ✓ | should |
| Network compression | linear algebra + FVA | ✓ | should; shrinks MILPs |
| Flux coupling analysis | LP series | ✓ | later |
| Dynamic FBA (incl. DFBAlab lexicographic) | ODE + LP | ✓ | later |
| Strain design: OptKnock, RobustKnock, OptForce, MCS, OptGene | MILP / evolutionary | ✓ but hard MILPs | later |
| EFMs | double description | – | later |

**Omics integration:**
- **E-Flux:** LP (in eflux-rs).
- **E-Flux2 (min ‖v‖₂) and SPOT (QCQP):** both need quadratics, so implement them as L1/L∞ variants, which are LPs. Document that results differ from the published values. **Should.**
- **GIMME:** LP. **Must/should.**
- **iMAT:** MILP. **Should.**
- **INIT / tINIT / ftINIT:** MILP. **Later.**
- **MBA, mCADRE, CORDA, REMI:** **later.**

**Thermodynamics, enzymes, resources:**
- **TFA (pytfa):** MILP plus ΔG data. **Later.**
- **GECKO 3, sMOMENT:** LP, done by augmenting the model with enzyme pseudo-metabolites or a pool row. **Should.** Needs general linear rows.
- **ETFL:** MILP. **Later.**
- **ME-models / RBA:** bisection over μ with an LP each step. ME-models need quad-precision LP, which is a solver-precision limitation. **Later.**
- **Community models:** SteadyCom (LP + bisection) and MICOM (QP; an L1 or max-min LP is a substitute). **Later.**

**QP dependencies and LP alternatives:**

| Method | LP alternative |
|---|---|
| MOMA | linear MOMA or ROOM |
| E-Flux2 | L1 + lexicographic tie-break |
| SPOT | L1/L∞ ball |
| MICOM cooperative trade-off | L1 or max-min fairness |
| fbc v3 quadratic constraints | reject on read |

## 4. Architectural implications

1. **General linear constraint rows and auxiliary variables in the model**, not just S, lb and ub. Needed for MAT C/d, fbc v3, sMOMENT, ROOM/iMAT indicators and SteadyCom. COBREXA 2's constraint trees are a good model.
2. **Multi-stage solves with warm starts**: pFBA, lexicographic optimization, FVA, deletion scans.
3. **Batch parallelism**: FVA, deletions, sampling.
4. **Sparse linear algebra**: rank, null space and conservation relations, for QC, ll-FBA and samplers.
5. **Solver risks**: genome-scale MILP throughput (iMAT, ll-FBA, TFA, MCS, tINIT); extended precision for ME-models. Benchmark early.
6. **Cross-validation**: FROG reports compared with cobrapy in CI.
