# Dynamic FBA

FBA predicts a steady state. Dynamic FBA follows a batch culture over time instead: the cells take up nutrients, grow, and secrete products until something runs out. fluxome uses the static optimization approach (Mahadevan et al. 2002). The time course is split into steps, and each step solves one FBA, warm-started from the step before.

```rust,noplayground
let run = model
    .dfba()
    .biomass(0.01)                              // gDW/L at the start
    .metabolite("EX_glc__D_e", 15.0)            // track glucose, 15 mmol/L
    .uptake("EX_glc__D_e", 10.0, 0.015)         // Michaelis-Menten: vmax, Km
    .metabolite("EX_ac_e", 0.0)                 // and secreted acetate
    .step(0.05)
    .until(16.0)
    .run()?;
let end = run.last();
println!("{:.1} h: {:.3} gDW/L", end.time, end.biomass);
```

At each step:
1. **Uptake limits.** Every tracked metabolite's uptake is limited to the smaller of two rates:
   - its Michaelis–Menten rate \\(v_{\max} S / (K_m + S)\\), if one was set;
   - what is left, \\(S / (X \Delta t)\\).
2. **FBA.** One FBA gives the growth rate \\(\mu\\) and the exchange fluxes \\(v\\).
3. **Update.** Biomass grows to \\(X e^{\mu \Delta t}\\), and each concentration changes by \\(v X (e^{\mu \Delta t} - 1) / \mu\\). This is the exact solution for constant fluxes over the step, so a coarse step stays accurate in the exponential phase.

The run stops at `until`, or as soon as the culture can't grow. `run.points` has, for each step:
- the time;
- the biomass;
- the growth rate during the step;
- every tracked concentration (`run.concentration(point, "EX_glc__D_e")`).

Exchanges are read in the BiGG orientation (`glc__D_e <=>`, where uptake is negative flux). Reactions written the other way are handled.

```console
$ fluxome dfba e_coli_core.json --metabolite EX_glc__D_e=15 --metabolite EX_ac_e=0 \
    --uptake EX_glc__D_e=10:0.015 --step 0.05 --until 16
```

Piped output is a TSV time series, ready for plotting.
