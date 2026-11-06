# Roadmap

Priorities come from the [capability survey](design/capabilities.md) and from what [eflux](https://github.com/cgaray/eflux) needs.

## Done

- COBRA JSON read/write.
- SBML read: Level 2 COBRA notes, Level 3 fbc v1–v3, annotations, SBO terms, groups (subsystems).
- SBML write: Level 3 fbc v2 (v3 with constraints), groups, annotations.
- Gene-reaction rules.
- Linear constraints beyond mass balance.
- FBA, pFBA, FVA, single and double gene/reaction deletions; warm-started and parallel.
- Flux sampling (OptGP), parallel and reproducible.
- The `fluxome` command.
- Linear MOMA and ROOM, alone and in deletion scans.
- Production envelopes, phenotype phase planes and minimal media (least total uptake, or fewest uptakes as a MILP, with alternatives).
- Pluggable LP solvers: feasible, HiGHS, or any `LpSolver`.
- Model quality checks (memote-style): mass and charge balance, stoichiometric consistency, energy-generating cycles, biomass weight and precursors, blocked reactions, dead ends, duplicates, annotation coverage.

## Next

- **Loop removal** from flux solutions (CycleFreeFlux).
- **GIMME** for expression data.
- **eflux on fluxome:** move eflux-rs's model, SBML, rule and LP code onto fluxome. Its legacy behaviors stay in eflux-rs as options.

## Later

| Area | Methods |
|---|---|
| Analyses | loopless FBA (MILP), geometric FBA, FASTCORE, gap-filling |
| Expression data | iMAT; E-Flux2 and SPOT as linear variants |
| Model files | COBRA Toolbox `.mat` (with coupling constraints), RAVEN YAML |
| Quality and reproducibility | FROG reports, annotation and SBO checks |
| Further out | dynamic FBA, thermodynamic FBA, strain design, community models |

feasible has no quadratic programming, so methods that need it (MOMA, E-Flux2, SPOT, MICOM) use or are planned as linear reformulations. The survey lists each one's standard form and its linear alternative.
