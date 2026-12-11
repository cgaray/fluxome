# Gene and reaction deletions

```rust,noplayground
let genes = model.deletions().run()?;                                // every gene, one at a time
let two = model.deletions().reactions().only(["PGI", "ATPM"]).run()?;
let pairs = model.deletions().only(["b3916", "b1723", "b4025"]).pairs().run()?;
```

A deletion fixes the deleted reactions' fluxes to zero and re-optimizes. Deleting a gene removes every reaction whose [rule](models.md#gene-reaction-rules) fails without it. Isozymes (`or`) protect each other, and a complex (`and`) fails when any of its subunits is lost.

| Setting | Does |
|---|---|
| `.genes()` | delete genes (the default) |
| `.reactions()` | delete reactions instead |
| `.only([..])` | only these genes or reactions, by id or index |
| `.pairs()` | every unordered pair instead of one at a time |

`run()` returns a `DeletionResult`: the `wild_type` optimum and a list of `Deletion`s, in order. Each `Deletion` has:
- `ids` and `indices` of what was deleted (it prints as `b3916+b1723`);
- `objective`, the optimum afterwards, or `None` if no feasible flux remains;
- `relative`, that optimum as a fraction of the wild type's.

`result.get("b1779")` finds a single deletion by id. `result.lethal(threshold)` iterates over the deletions that leave less than `threshold` of the wild type's objective, or none.

All scans run in parallel. Each thread restores the bounds after each deletion and starts the next solve from the last basis. On `e_coli_core`, all 137 single-gene deletions take a few milliseconds.

## Essential genes

```rust,noplayground
{{#include ../../../crates/fluxome/examples/deletions.rs:essential}}
```

```text
7 of 137 genes are essential:
b0720 b1136 b1779 b2415 b2416 b2779 b2926
```

(`cargo run --release --example deletions`)

These are the seven essential genes cobrapy finds on this model, in aerobic glucose medium:
- citrate synthase (*gltA*, b0720);
- isocitrate dehydrogenase (*icd*, b1136);
- glyceraldehyde-3-phosphate dehydrogenase (*gapA*, b1779);
- the PTS glucose transporter's HPr and enzyme I (*ptsH*, *ptsI*, b2415/b2416);
- enolase (*eno*, b2779);
- phosphoglycerate kinase (*pgk*, b2926).

The command line shows which reactions each deletion knocks out:

```text
$ fluxome delete e_coli_core.xml --lethal
e_coli_core  maximize BIOMASS_Ecoli_core_w_GAM

  wild type  0.8739

  gene     objective   of wild type            knocks out
  b0720            0           0.0%   lethal   CS
  b2779            0           0.0%   lethal   ENO
  b2416   infeasible                  lethal   FRUpts2 GLCpts
  b2415   infeasible                  lethal   FRUpts2 GLCpts
  b1779            0           0.0%   lethal   GAPD
  b1136            0           0.0%   lethal   ICDHyr
  b2926            0           0.0%   lethal   PGK

  7 of 137 deletions lethal (below 1% of the wild type)
```

Without the PTS, no glucose enters at all. Even the maintenance demand can't be met, so the problem is infeasible rather than showing zero growth.

Many more deletions slow growth without stopping it:

```rust,noplayground
{{#include ../../../crates/fluxome/examples/deletions.rs:reduced}}
```

```text
 24.2%  b2276 b2277 b2278 b2279 b2280 b2281 b2282 b2283 b2284 b2285 b2286 b2287 b2288 s0001
 42.8%  b3731 b3732 b3733 b3734 b3735 b3736 b3737 b3738
 80.6%  b3919
 89.5%  b0116
 91.2%  b0114 b0115
 93.2%  b0721 b0722 b0723 b0724
 94.5%  b3236
```

The groups are complexes, whose subunits fail together:
- NADH dehydrogenase I (*nuo*, b2276–b2288), at 24%;
- ATP synthase (*atp*, b3731–b3738), at 43%;
- pyruvate dehydrogenase (b0114–b0116);
- succinate dehydrogenase (*sdh*, b0721–b0724).

`s0001` is the model's placeholder for spontaneous reactions. It is the sole "gene" of O₂ and CO₂ diffusion, so deleting it acts like the loss of respiration.

## Isozymes and pairs

The two phosphofructokinases, *pfkA* (b3916) and *pfkB* (b1723), cover for each other. Deleting either one alone changes nothing, and deleting both removes PFK:

```text
$ fluxome delete e_coli_core.xml b3916 b1723 --pairs
...
  gene          objective   of wild type      knocks out
  b3916+b1723      0.7040          80.6%      PFK
```

A pair scan covers \\(n(n-1)/2\\) pairs: about 9,300 for `e_coli_core`'s 137 genes, and 1.15 million for iML1515's 1,516. Most pairs need no LP, for two reasons:
- **Inactive in the wild type:** if neither gene's reactions carry flux in the wild type's parsimonious solution, the pair keeps the wild type's optimum.
- **Single deletions settle many pairs:** the scan solves each single deletion first. Deleting a second gene only removes options. If the first gene's mutant solution doesn't use the second gene's reactions, it is also the pair's optimum. And if a single deletion is infeasible, every pair containing that gene is infeasible too.

Without ids, `fluxome delete MODEL --pairs` scans every pair. That takes 0.06 s for `e_coli_core`, against 9 s for cobrapy's `double_gene_deletion`, and 34 s for all of iML1515.

## Deleting reactions

Deleting a reaction blocks it regardless of its rule. Some deletions raise growth:

```text
$ fluxome delete e_coli_core.xml --reactions PGI ATPM
...
  reaction   objective   of wild type
  PGI           0.8632          98.8%
  ATPM          0.9166         104.9%
```

`ATPM` is the non-growth-associated maintenance demand, a fixed drain of ATP. Removing it frees that ATP for growth. It's a reminder that "deletion" means the flux is fixed to zero, whatever the reaction represents.

## Beyond optimal growth: MOMA and ROOM

FBA assumes that a mutant immediately reaches a new optimum. Right after a knockout, a cell is more likely to stay close to its old metabolism. Two methods predict that, starting from the wild type's fluxes \\(w\\), usually its [pFBA](pfba-fva.md#parsimonious-fba) solution:

- **Linear MOMA** (Segrè et al. 2002) gives the feasible fluxes closest to \\(w\\): it minimizes \\(\sum_j \lvert v_j - w_j \rvert\\). The original MOMA used the squared distance, a QP. The 1-norm version needs only an LP and is the one cobrapy's `linear=True` solves.
- **ROOM** (Shlomi et al. 2005) gives the fluxes with the fewest *significant* changes. A flux changes significantly when it leaves \\(w \pm (\delta \lvert w \rvert + \epsilon)\\), with \\(\delta = 0.03\\) and \\(\epsilon = 0.001\\) by default. ROOM is a MILP with one binary variable per reaction. `.linear()` solves its LP relaxation, which is faster but approximate.

```rust,noplayground
let wild_type = model.pfba().run()?;
let mutant = model.without_genes(["b4025"])?;      // pgi
let moma = mutant.moma(&wild_type).run()?;
let room = mutant.room(&wild_type).delta(0.05).run()?;
println!("growth: FBA {:.4}, MOMA {:.4}, ROOM {:.4}", mutant.fba()?.objective, moma.objective, room.objective);
```

`without_genes` and `without_reactions` give a copy of the model with the deleted reactions blocked. `without` takes genes and reactions together, as the CLI's `--knockout` does: `model.without(["b1779", "PFL"])`. The `objective` of a MOMA or ROOM solution is the model's objective at the predicted fluxes, as for pFBA.

Deletion scans take either method:

```text
$ fluxome delete e_coli_core.json b4025 b0767 --moma
  gene    objective   of wild type
  b4025      0.8426          96.4%
  b0767      0.8322          95.2%
```

In code, the scan is `model.deletions().moma().run()?` (or `.room()`). The scan builds the MOMA or ROOM problem once and warm-starts each deletion from the last one. A deletion that only removes reactions without flux in the wild type needs no solve at all, because the wild type's fluxes remain the closest feasible solution.
