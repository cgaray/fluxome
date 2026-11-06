# Performance

fluxome is built to make the analyses that solve thousands of LPs cheap: FVA, deletion scans, sampling, envelopes and quality checks. The numbers below compare it with cobrapy 0.32 (GLPK) on the same machine, an Apple M5 Pro with 18 cores. Both give the same answers: the same optima, the same FVA ranges, the same lethal genes, the same minimal media.

| Task | Model | fluxome | cobrapy | Speedup |
|---|---|---:|---:|---:|
| Read COBRA JSON | iML1515 | 25 ms | 1.29 s | 52× |
| Read MATLAB `.mat` | iML1515 | 45 ms | 0.51 s | 11× |
| FBA, repeated (Python) | iML1515 | 1.2 ms | 19 ms | 16× |
| pFBA | iML1515 | 0.27 s | 4.2 s | 16× |
| pFBA | Recon3D | 5.6 s | 19.3 s | 3.5× |
| FVA, every reaction | iML1515 | 1.1 s | 54 s | 48× |
| Single gene deletions | iML1515 | 0.53 s | 18.6 s | 35× |
| Double gene deletions, all 9,316 pairs | e_coli_core | 0.06 s | 8.9 s | 150× |
| Double gene deletions, all 1.15 million pairs | iML1515 | 34 s | about 2 h (estimated) | ≈200× |
| Flux sampling, 1000 samples (OptGP) | e_coli_core | 0.17 s | 3.3 s | 19× |
| Production envelope, 20 points | iML1515 | 0.24 s | 3.2 s | 13× |
| Phenotype phase plane, 20 × 20 | iML1515 | 0.62 s | 81 s | 130× |
| Minimal medium, fewest components (MILP) | iML1515 | 1.1 s | 2.7 s | 2.4× |
| Loopless FVA, every reaction | iML1515 | 16 s | fails (bound error) | |
| Loopless FVA, every reaction | e_coli_core | 0.2 s | 0.5 s | 2.5× |
| FASTCC (consistent reactions) | iML1515 | 4 s | — | |
| All quality checks (`fluxome check`) | iML1515 | 3.4 s | — | |

cobrapy's times are for one process, its fastest setting on these models: its worker pool costs more to start than it saves. fluxome uses every core. The Python column means fluxome called from Python through its [bindings](python.md); the Rust API and the command line are at least as fast.

## Where the speed comes from

Most of the gain isn't raw solver speed but solving fewer and easier LPs.

- **Warm starts.** Each analysis keeps one LP per thread and changes it in place, only bounds or the objective. Every solve starts from the previous optimal basis, so it typically takes a handful of simplex iterations instead of a thousand. The feasible solver is tuned for exactly these re-solves.
- **Skipping LPs that can't change anything.**
  - **FVA:** a reaction that any solution so far has at a bound has that bound as its minimum or maximum, so the LP is skipped.
  - **Single deletions:** a deletion that only removes reactions without flux in the parsimonious wild type keeps the optimum, so no LP is solved. On iML1515, that leaves 301 of 1,516 genes to solve.
  - **Double deletions:** a pair whose reactions a single mutant's solution already avoids gets that mutant's optimum. If either single deletion is infeasible, so is the pair.
- **Exact loopless FVA without a MILP per reaction.**
  - First, one FVA of the closed network finds the 72 reactions of iML1515 that can be part of a cycle.
  - Every extreme of the plain LP is checked with CycleFreeFlux; only the 72 extremes that cycles reach are re-solved as MILPs.
  - Those MILPs carry the loop law for the cyclic reactions alone.
- **Solving in a good order.** FVA runs all minimizations, then all maximizations. Consecutive LPs are then close to each other, which needs 2–3× fewer simplex iterations than alternating the minimum and maximum of each reaction.
- **Parallelism without oversubscription.** Scans are split into contiguous chunks, one LP copy per thread, and each solve uses a single thread.
- **No per-solve overhead.** The LP is built once from the model, in about 1 ms for iML1515. There is no modeling layer between the analyses and the solver.

## Reproducing

```console
$ cargo run --release --example fva_bench -- iML1515.json          # FBA, FVA, deletions per solver
$ cargo run --release --example envelope_bench -- iML1515.json
$ cargo run --release --example expression_bench -- iML1515.json
$ python crates/fluxome-py/bench/bench_cobra.py iML1515.json       # against cobrapy
```

Add `--features highs` to the cargo commands to time HiGHS alongside feasible.

The genome-scale models come from [BiGG](http://bigg.ucsd.edu/models). Timings vary with the machine and its load; the ratios are what carry over.

## Where fluxome isn't faster yet

- **A first solve from scratch** of a genome-scale LP takes about 60 ms for iML1515. Later solves of the same LP take about 1 ms.
- **Large MILPs** such as iMAT on iML1515 are faster with HiGHS (`--solver highs`) than with feasible for now.
