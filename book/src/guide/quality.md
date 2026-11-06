# Model quality

```rust,noplayground
let report = model.check().run()?;
println!("score {:.0}%", 100.0 * report.score());
for f in report.iter() {
    println!("{} {}: {}", f.verdict(), f.title, f.summary);
}
assert!(report["energy_cycles"].items.is_empty());
```

`check` runs the tests of [memote](https://memote.readthedocs.io) that say whether a model can be trusted, plus a few more. Each check gives a `Finding` with:
- a score from 0 to 1 (the fraction of what was checked that is fine);
- a verdict: pass at 1, warn from 0.9, fail below that, or info for unscored checks;
- a one-line summary;
- the offending reactions or metabolites, with details: `"PGK: C -1, H -2"`.

The report's `score()` is the mean of the scores.

| Check | Fails when |
|---|---|
| `mass_balance`, `charge_balance` | an internal reaction's elements or charges don't sum to zero |
| `stoichiometric_consistency` | some metabolite can't be given a positive mass that every internal reaction conserves |
| `energy_cycles` | with every boundary closed, a cofactor can be regenerated from nothing |
| `growth` | the objective can't carry flux in the model's medium |
| `biomass_precursors` | a biomass component can't be produced |
| `biomass_weight` | the biomass reaction doesn't make 1 g/mmol of biomass, within 0.1% |
| `blocked_reactions` | a reaction can't carry flux in the model's medium |
| `dead_ends`, `disconnected` | a metabolite can only be produced or only consumed, or is in no reaction |
| `duplicates` | two internal reactions have the same stoichiometry, up to direction and scale |
| `formulas`, `charges`, `annotations`, `sbo_terms` | an entity lacks the information |
| `gene_rules` | (info) internal reactions without a gene rule; spontaneous reactions legitimately have none |

*Internal* reactions are those that are neither boundary reactions nor biomass reactions.
- **Boundary reactions** have a single metabolite, or the SBO term for an exchange, demand or sink.
- **Biomass reactions** have SBO:0000629, or "biomass" in their id or name.

## How the flux checks work

- **Stoichiometric consistency** (Gevorgyan et al. 2008). This is one LP over metabolite masses \\(m \ge 0\\) with \\(S_{\text{int}}^\top m = 0\\). The LP maximizes the number of metabolites with a positive mass. A metabolite that can't have one is created or destroyed by some combination of internal reactions, as in `A → 2 A`.
- **Energy-generating cycles** (Fritzemeier et al. 2017). All boundary reactions are closed, and internal reactions are limited to \\([-1, 1]\\) in their allowed directions. For each cofactor, one drain reaction is added and maximized. A positive optimum means the cofactor can be regenerated from nothing. Such a cycle inflates every growth prediction, so a single one fails the check.
  - The drains are ATP, GTP, CTP, UTP and ITP hydrolysis; NADH, NADPH, FADH2 and FMNH2 oxidation; the quinols; acetyl-CoA hydrolysis; and the proton gradient.
  - They are found by BiGG ids in the cytosol (`atp_c`, ...). A model with other ids is reported as untested.
- **Biomass precursors.** Each biomass reactant gets a demand reaction, which is maximized alone in the model's medium.
- **Blocked reactions** use [FASTCC](expression.md#context-specific-models-fastcore). It finds the same reactions as FVA over the whole feasible space, with far fewer LPs.

`check().flux(false)` skips the LP checks, for a quick look. The rest takes a fraction of a second even on Recon3D.

## On the command line

```console
$ fluxome check e_coli_core.json
e_coli_core  score 91%
  ✓ Mass balance                74 of 74 internal reactions with known formulas balanced
  ✓ Charge balance              74 of 74 internal reactions with known charges balanced
  ✓ Stoichiometric consistency  consistent: every one of 72 metabolites can have a conserved positive mass
  ✓ Energy-generating cycles    none for the 6 cofactors tested
  ✓ Growth                      the objective reaches 0.8739
  ✗ Biomass precursors          12 of 16 biomass components can be produced
      nad_c
      nadph_c
      accoa_c
      atp_c
  ✗ Biomass weight              0 of 1 biomass reaction weigh 1 g/mmol (within 0.1%)
      BIOMASS_Ecoli_core_w_GAM: 1.541 g/mmol
  ...
```

These two failures are real. e_coli_core's biomass reaction weighs 1.54 g/mmol, and the core network can't make nucleotides or cofactors from scratch.

| Option | Does |
|---|---|
| `--quick` | skips the LP checks |
| `--all` | lists every offending item, not only the first five |
| `--strict` | exits with an error if any check fails, for CI pipelines |

`--json` writes the whole report, and piped output is a TSV with one row per check.

## Filling gaps

A draft model often can't grow because some reactions are missing. `gapfill` finds the fewest reactions from a database (a "universal" model, such as all of BiGG's reactions) that let the objective reach a value:

```rust,noplayground
let universal = fluxome::read("universal.json")?;
let fills = model.gapfill(&universal).growth(0.05).alternatives(3).run()?;
// [["BYPASS"], ["ENO", "PGM"], ...]: reaction ids of each solution, fewest first
```

```console
$ fluxome gapfill draft.json universal.json --growth 0.05 --alternatives 3
```

The database's reactions are merged into a copy of the model, with metabolites matched by id. Each added reaction gets a binary switch, and a MILP minimizes how many are switched on. Each further alternative excludes the sets found before. Options:

| Option | Does |
|---|---|
| `.growth(x)` | the objective value to reach; by default 1% of what the whole database allows |
| `.alternatives(k)` | up to `k` different solutions |
| `.exchanges(true)` | also offers an exchange reaction for every metabolite of the model, for missing uptakes |

`model.remove_reactions(["ENO", "PGM"])?` removes reactions, which is how the example above was made.

FASTCC ([Gene expression](expression.md#context-specific-models-fastcore)) finds the same unblocked reactions as the `blocked_reactions` check, and `fluxome fastcc MODEL --out FILE` writes the model without the blocked ones.
