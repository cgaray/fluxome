# Strain design

Metabolic engineering asks which genes to delete so that a cell must make a product in order to grow. OptKnock (Burgard et al. 2003) answers it for reaction knockouts:

```rust,noplayground
let design = model.optknock("EX_succ_e").max_knockouts(2).min_growth(0.1).run()?;
println!("knock out {:?}: growth {:.3}, succinate {:.2} (at least {:.2})",
         design.knockouts, design.growth, design.production, design.guaranteed);
```

```console
$ fluxome optknock e_coli_core.json EX_succ_e -k 2 --min-growth 0.1
  knock out   PGI, CO2t
  growth      0.1970
  EX_succ_e   9.6076 at most, at maximal growth
  guaranteed  9.6076 at least, at maximal growth
```

| Option | Does |
|---|---|
| `.max_knockouts(k)` | at most `k` knockouts (default 1) |
| `.min_growth(x)` | the mutant must still grow at `x` |
| `.candidates([..])` | the reactions that may be knocked out; by default every internal reaction with a gene rule whose deletion isn't lethal |
| `.big_m(m)` | the bound on dual variables in the MILP (default 1000) |

## How it works

OptKnock is a bilevel problem. The engineer chooses knockouts to maximize the product; the cell then maximizes its growth. By LP duality, the cell's problem is optimal exactly when its primal and dual are both feasible and their objectives are equal. Writing those conditions as constraints turns the two levels into one MILP:
- Each candidate gets a binary switch \\(y\\) that scales its bounds.
- The products of \\(y\\) with dual variables become extra columns, linearized with big-M rows.

Among equally productive designs, the one with the fewest knockouts wins.

OptKnock is optimistic: among the fluxes of maximal growth, it assumes the cell makes the most product. So fluxome checks every design on the mutant itself and reports both numbers. `production` is the most product at maximal growth, and `guaranteed` is the least. A design whose guaranteed production is close to its production truly couples the product to growth.

The tests compare OptKnock's optimum with brute force over every single and double knockout of 15 candidates in e_coli_core. Both find the same best production.
