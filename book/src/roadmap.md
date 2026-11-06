# Roadmap

Priorities come from the [capability survey](design/capabilities.md) and from what [eflux](https://github.com/cgaray/eflux) needs.

## Done

- COBRA JSON read/write.
- SBML read: Level 2 COBRA notes, Level 3 fbc v1–v3, annotations, SBO terms, groups (subsystems).
- SBML write: Level 3 fbc v2 (v3 with constraints), groups, annotations.
- COBRA Toolbox `.mat` read and write (v5–v7, with coupling constraints), in pure Rust.
- Gene-reaction rules.
- Linear constraints beyond mass balance.
- FBA, pFBA, FVA, single and double gene/reaction deletions; warm-started and parallel.
- Flux sampling (OptGP), parallel and reproducible.
- The `fluxome` command.
- Dynamic FBA of batch cultures.
- Gap-filling (MILP, with alternatives).
- Communities with SteadyCom.
- OptKnock (reaction knockouts), checked against brute force.
- FASTCC and FASTCORE (context-specific models).
- Loopless FVA (exact: CycleFreeFlux, then the loop-law MILP where needed).
- Loop removal (CycleFreeFlux) and exchange summaries.
- Linear MOMA and ROOM, alone and in deletion scans.
- Production envelopes, phenotype phase planes and minimal media (least total uptake, or fewest uptakes as a MILP, with alternatives).
- Pluggable LP solvers: feasible, HiGHS, or any `LpSolver`.
- Model quality checks (memote-style): mass and charge balance, stoichiometric consistency, energy-generating cycles, biomass weight and precursors, blocked reactions, dead ends, duplicates, annotation coverage.
- Expression data: E-Flux, GIMME and iMAT.

## Next

- **eflux on fluxome:** move eflux-rs onto fluxome's model, SBML, rules, LP and E-Flux (`model.eflux`). Its legacy behaviors (uniform ±1 bounds, zero expression left unconstrained, the early exchange `break`) stay in eflux-rs as options.

## Later

| Area | Methods |
|---|---|
| Analyses | geometric FBA |
| Expression data | E-Flux2 and SPOT as linear variants |
| Model files | RAVEN YAML; MAT v7.3 (HDF5) |
| Quality and reproducibility | FROG reports, annotation and SBO checks |
| Further out | thermodynamic FBA, more strain design (OptGene, gene knockouts, FSEOF), community methods beyond SteadyCom (cooperative trade-off, MICOM) |

feasible has no quadratic programming, so methods that need it (MOMA, E-Flux2, SPOT, MICOM) use or are planned as linear reformulations. The survey lists each one's standard form and its linear alternative.
