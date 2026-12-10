# fluxome

Constraint-based metabolic modeling (FBA and friends) for Python, written in Rust on the pure-Rust [feasible](https://github.com/cgaray/feasible) solver. The API is close to cobrapy's and gives the same answers; on genome-scale models FVA and gene deletions run about 25× faster than cobrapy in the same process.

```sh
pip install fluxome            # numpy and pandas are optional: pip install "fluxome[pandas]"
```

```python
import fluxome

model = fluxome.read("e_coli_core.xml")              # SBML, COBRA JSON or COBRA Toolbox .mat
sol = model.fba()                                    # sol.objective, sol["PGK"], sol.fluxes
model.reactions["EX_o2_e"].lower_bound = -5          # handles write through to the model
ranges = model.fva(["PGI", "PFK"], fraction=0.9)     # {id: (min, max)}, .to_pandas()
essential = [d.id for d in model.deletions().lethal()]
samples = model.sample(1000, fraction=0.9).to_numpy()
with model:                                          # changes are undone on exit
    model.objective = "ATPM"
```

Also: pFBA, loopless FVA, MOMA and ROOM, gap-filling, production envelopes, minimal media, E-Flux, GIMME, iMAT, FASTCORE, OptKnock, SteadyCom, dynamic FBA and memote-style quality checks. Analyses run on every core and release the GIL.

Documentation and the command-line tool: <https://github.com/cgaray/fluxome>.
