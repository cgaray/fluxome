# Communities

Microbes rarely live alone: they compete for nutrients and feed each other. `Community` joins several models into one environment, and SteadyCom (Chan et al. 2017) finds how fast the community can grow, and in what proportions.

```rust,noplayground
let a = fluxome::read("species_a.json")?;
let b = fluxome::read("species_b.json")?;
let community = fluxome::Community::new([("a", &a), ("b", &b)])?;
let result = community.steadycom().run()?;
println!("community growth {:.3}/h", result.growth);
for (name, abundance) in &result.abundances {
    println!("  {name}: {:.1}%", 100.0 * abundance);
}
```

```console
$ fluxome community species_a.json species_b.json --names a,b
```

```python
fluxome.steadycom({"a": a, "b": b})    # {"growth": ..., "abundances": {"a": ..., "b": ...}}
```

## The joint model

- **Ids:** each member's reactions and metabolites get its name as a prefix (`a__PGK`).
- **Shared metabolites:** metabolites in the external compartment `e` are shared. One member can take up what another secretes.
- **Exchanges:** each member's own exchange reactions are replaced by one community exchange per shared metabolite. Its bounds are the loosest of the members': if either member may take up 10 mmol of glucose, so may the community. Change the medium through `community.model_mut()`.
- **Gene rules:** dropped from the joint model, because gene ids differ between members.

## SteadyCom

At steady state, every member of a stable community grows at the same rate \\(\mu\\); otherwise the fastest would take over.

- **Variables:** member \\(k\\) has an abundance \\(X_k\\), its share of the community's biomass, with \\(\sum_k X_k = 1\\). Its fluxes per gram of community biomass are \\(V_k = X_k v_k\\).
- **Constraints:**
  - every bound scales with abundance: \\(\ell X_k \le V_k \le u X_k\\);
  - the biomass reaction runs at \\(V_{\text{bio},k} = \mu X_k\\).
- **Search:** for a fixed \\(\mu\\) this is an LP, feasible when the abundances can sum to 1. Bisection on \\(\mu\\) finds the largest feasible rate.

The result has the growth rate, the abundances, and the joint model's fluxes per gram of community biomass. Divide a member's fluxes by its abundance to get its specific rates.

The tests include an obligate cross-feeding pair. Neither member grows alone: A takes up the substrate and makes a; B lives on a and makes b, which A needs. SteadyCom finds the analytic optimum, \\(\mu = 10/1.001\\) with A at 1% of the biomass.
