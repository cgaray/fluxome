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

A pair scan over \\(n\\) genes solves \\(n(n-1)/2\\) LPs, about 9,300 for `e_coli_core`'s 137 genes. Restrict it to the genes of interest, for example those that aren't essential on their own.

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
