# Roadmap

Priorities come from the [capability survey](design/capabilities.md) and from what [eflux](https://github.com/cgaray/eflux) needs.

## Done

- COBRA JSON read/write.
- SBML read: Level 2 COBRA notes, Level 3 fbc v1–v3, annotations, SBO terms, groups (subsystems).
- SBML write: Level 3 fbc v2 (v3 with constraints), groups, annotations.
- Gene-reaction rules.
- Linear constraints beyond mass balance.
- FBA, pFBA, FVA, single and double gene/reaction deletions; warm-started and parallel.
- The `fluxome` command.

## Next

- **Model quality checks**, in the spirit of [memote](https://memote.readthedocs.io):
  - mass and charge balance;
  - blocked and dead-end reactions;
  - stoichiometric consistency;
  - energy-generating cycles;
  - biomass composition (1 g/mmol) and precursor production;
  - duplicate reactions.
- **Loop removal** from flux solutions (CycleFreeFlux).
- **GIMME** for expression data.
- **eflux on fluxome:** move eflux-rs's model, SBML, rule and LP code onto fluxome. Its legacy behaviors stay in eflux-rs as options.

## Later

| Area | Methods |
|---|---|
| Analyses | loopless FBA (MILP), linear MOMA, ROOM, geometric FBA, phenotype phase planes, minimal media, FASTCORE, gap-filling, flux sampling |
| Expression data | iMAT; E-Flux2 and SPOT as linear variants |
| Model files | COBRA Toolbox `.mat` (with coupling constraints), RAVEN YAML |
| Quality and reproducibility | FROG reports, annotation and SBO checks |
| Further out | dynamic FBA, thermodynamic FBA, strain design, community models |

feasible has no quadratic programming, so methods that need it (MOMA, E-Flux2, SPOT, MICOM) are planned as linear reformulations. The survey lists each one's standard form and its linear alternative.
