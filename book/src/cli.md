# Command line

```text
fluxome <COMMAND> <MODEL> [ARGS] [OPTIONS]
```

`MODEL` is an SBML (`.xml`, `.sbml`), COBRA JSON (`.json`) or COBRA Toolbox MATLAB (`.mat`) file, optionally gzipped (`.xml.gz`).

| Command | Does |
|---|---|
| `fluxome info MODEL` | size, objective and medium |
| `fluxome find MODEL TEXT` | reactions, metabolites and genes whose id or name contains `TEXT` |
| `fluxome show MODEL ID...` | a reaction's equation, bounds and gene rule; the reactions a metabolite or gene takes part in |
| `fluxome fba MODEL` | [flux balance analysis](guide/fba.md); the reactions that carry flux, largest first (`--all` for every one, `--summary` for uptakes and secretions, `--loopless` to remove cycles) |
| `fluxome pfba MODEL` | [parsimonious FBA](guide/pfba-fva.md#parsimonious-fba) (`--fraction`, `--all`) |
| `fluxome fva MODEL [REACTION...]` | [flux ranges](guide/pfba-fva.md#flux-variability-analysis) of the given reactions, or all (`--fraction`, `--loopless`) |
| `fluxome sample MODEL` | [flux samples](guide/sampling.md) (`-n`, default 1000; `--thinning`, `--seed`, `--fraction`); a summary per reaction in a terminal, one row per sample with `--tsv` |
| `fluxome delete MODEL [ID...]` | [gene deletions](guide/deletions.md), or reaction deletions with `--reactions`; every pair of the ids (or of all) with `--pairs`; only the lethal ones with `--lethal` (below `--threshold`, default 0.01); [MOMA or ROOM](guide/deletions.md#beyond-optimal-growth-moma-and-room) with `--moma` / `--room` |
| `fluxome eflux MODEL EXPRESSION` | [E-Flux](guide/expression.md#e-flux): bounds scaled by expression (`--normalize`, `--pfba`) |
| `fluxome gimme MODEL EXPRESSION` | [GIMME](guide/expression.md#gimme) (`--threshold`, `--fraction`) |
| `fluxome imat MODEL EXPRESSION` | [iMAT](guide/expression.md#imat), a MILP (`--low`, `--high`, `--epsilon`) |
| `fluxome envelope MODEL TARGET` | [production envelope](guide/envelopes.md#production-envelopes) of `TARGET` along the objective, or along `--x REACTION` (repeat for a grid); `--points`, default 20; a table and, for one axis, a plot of the band |
| `fluxome plane MODEL X Y` | [phenotype phase plane](guide/envelopes.md#phenotype-phase-planes): the optimum over a grid of two fluxes (`--points`, default 20), as a shaded map |
| `fluxome medium MODEL` | [minimal medium](guide/envelopes.md#minimal-media) for `--growth` (default 0.1): the least total uptake, or the fewest uptakes with `--minimize-components`; up to K media with `--alternatives K` |
| `fluxome check MODEL` | [quality checks](guide/quality.md) with a score (`--quick` skips LPs, `--all` lists everything, `--strict` fails on any failed check) |
| `fluxome gapfill MODEL UNIVERSAL` | [gap-filling](guide/quality.md#filling-gaps) from a database model (`--growth`, `--alternatives`, `--exchanges`) |
| `fluxome optknock MODEL TARGET` | [OptKnock](guide/strain-design.md) knockouts for a product (`-k`, `--min-growth`, `--candidates`) |
| `fluxome fastcc MODEL` | [consistent reactions](guide/expression.md#context-specific-models-fastcore) (`--out FILE` writes the consistent model) |
| `fluxome fastcore MODEL CORE...` | a context-specific model around the core (`@FILE` for ids from a file, `--out FILE`) |
| `fluxome dfba MODEL --metabolite EX=MM` | [dynamic FBA](guide/dfba.md) of a batch culture (`--uptake EX=VMAX:KM`, `--biomass`, `--step`, `--until`) |
| `fluxome community MODEL MODEL...` | [SteadyCom](guide/community.md): community growth and abundances (`--names a,b`) |
| `fluxome convert MODEL OUT` | write the model as COBRA JSON (`.json`), SBML (`.xml`, `.sbml`) or a COBRA Toolbox MATLAB file (`.mat`) |

Options for every command:

| Option | Does |
|---|---|
| `--objective R1=c1,R2=c2` | replace the objective; a bare id means coefficient 1 |
| `--minimize` | minimize the objective instead of maximizing it |
| `--bounds R=LO:HI,...` | set reactions' bounds; an empty side keeps the model's, `inf` is unbounded: `--bounds EX_o2_e=0:` (no oxygen uptake) |
| `--knockout ID,...` | knock out genes or reactions: `--knockout b1779,PFL`; a gene blocks every reaction whose rule fails without it |
| `--json` / `--tsv` | JSON, or tab-separated values |
| `--color auto\|always\|never` | color in the terminal (`auto` also honors `NO_COLOR`) |
| `--solver feasible\|highs\|glpk` | the [LP solver](guide/solvers.md) (or `FLUXOME_SOLVER`); `highs` and `glpk` need a build with `--features highs` or `--features glpk` |

They change the model before the command runs, so every analysis can start from another medium or a mutant:

```console
$ fluxome fba e_coli_core.xml --bounds EX_o2_e=0:              # anaerobic
$ fluxome delete e_coli_core.xml --knockout PFL --lethal       # in a PFL mutant
$ fluxome fva e_coli_core.xml --bounds EX_glc__D_e=-5:,EX_o2_e=-2:
```

`fluxome COMMAND --help` lists a command's options and examples.

Lists of ids can be separated by spaces or commas: `fluxome fva model.xml PGI PFK` and `fluxome fva model.xml PGI,PFK` are the same.

## Finding ids

Every analysis names reactions and genes by id, and models name them differently. `find` searches ids and names, ignoring case:

```text
$ fluxome find e_coli_core.xml acetate
               id        name
  reaction     ACKr      Acetate kinase                                    ac_c + atp_c <=> actp_c + adp_c
  reaction     ACt2r     Acetate reversible transport via proton symport   ac_e + h_e <=> ac_c + h_c
  reaction     EX_ac_e   Acetate exchange                                  ac_e ->
  metabolite   oaa_c     Oxaloacetate
  metabolite   ac_c      Acetate
  metabolite   ac_e      Acetate
```

`show` gives the details of one or more ids:

```text
$ fluxome show e_coli_core.xml ACKr
ACKr  reaction · Acetate kinase
  equation  ac_c + atp_c <=> actp_c + adp_c
  bounds    -1000 to 1000
  genes     b3115 or b2296 or b1849
```

For a metabolite or a gene, `show` lists the reactions it takes part in: `fluxome show e_coli_core.xml atp_c` lists every reaction that makes or uses ATP.

### Tab completion

With completion set up, Tab completes commands, options and model files, and also the ids of the model already on the command line:

```console
$ fluxome fba e_coli_core.xml --knockout b17<Tab>
b1723  -- pfkB
b1761  -- gdhA
b1773  -- ydjI
b1779  -- gapA
$ fluxome fba e_coli_core.xml --bounds EX_o<Tab>      # completes to EX_o2_e=
```

Homebrew sets it up for bash, zsh and fish. Otherwise, add one line to your shell's startup file:

```sh
echo 'source <(COMPLETE=bash fluxome)' >> ~/.bashrc
echo 'source <(COMPLETE=zsh fluxome)' >> ~/.zshrc
echo 'COMPLETE=fish fluxome | source' >> ~/.config/fish/completions/fluxome.fish
```

## Three kinds of output

**In a terminal**, fluxome writes for people: aligned tables, four decimals, and zeros as `0`. Only the reactions that matter are listed, and notes such as `uptake`, `fixed` or `lethal` are added:

```text
$ fluxome info e_coli_core.xml
e_coli_core
  95 reactions (20 boundary) · 72 metabolites · 137 genes · 2 compartments
  objective  maximize BIOMASS_Ecoli_core_w_GAM
  medium     EX_glc__D_e ≤ 10 · open: EX_co2_e, EX_h_e, EX_h2o_e, EX_nh4_e, EX_o2_e, EX_pi_e

$ fluxome delete e_coli_core.xml b1779 b4025 b3916 b2276
e_coli_core  maximize BIOMASS_Ecoli_core_w_GAM

  wild type  0.8739

  gene    objective   of wild type            knocks out
  b1779           0           0.0%   lethal   GAPD
  b4025      0.8632          98.8%            PGI
  b3916      0.8739         100.0%            nothing
  b2276      0.2117          24.2%            NADH16

  1 of 4 deletions lethal (below 1% of the wild type)
```

The `medium` line lists the uptakes a model allows. An uptake limited below 1000 is shown with its limit. Those at 1000 or more (the COBRA convention for "unlimited") are listed as open.

**Piped** into another program, or with `--tsv`, fluxome writes tab-separated values at full precision, every row included. Lines starting with `#` hold values such as the objective:

```text
$ fluxome fba e_coli_core.xml | head -4
# objective	0.8739215069684302
reaction	flux
PFK	7.477381962160283
PFL	0

$ fluxome delete e_coli_core.xml b1779 b4025 | cat
# wild_type	0.8739215069684302
gene	objective	relative
b1779	0	0
b4025	0.863159552208418	0.9876854446604196
```

**With `--json`**, fluxome writes one JSON object:

```text
$ fluxome delete e_coli_core.xml b1779 --json
{"wild_type":0.8739215069684302,"deletions":[{"ids":["b1779"],"objective":0.0,"relative":0.0,"lethal":true}]}

$ fluxome fva e_coli_core.xml EX_glc__D_e --json
{"objective":0.8739215069684302,"fraction":1.0,"ranges":{"EX_glc__D_e":[-10.0,-9.999999989090668]}}
```

Every command writes one object. `fluxes` maps every reaction id to its flux. A value that doesn't exist, such as the objective of an infeasible deletion or an infinite bound, is `null`.

| Command | JSON |
|---|---|
| `info` | `{id, metabolites, reactions, boundary_reactions, genes, constraints, compartments: [id], objective: "maximize …", medium: {exchange: uptake}}` |
| `find` | `{matches: [{kind, id, name, equation}]}`, `equation` for reactions only; exact ids first |
| `show` | `{items: [{kind, id, name, …}]}`: a reaction adds `equation, lower_bound, upper_bound, gene_rule, subsystem, objective_coefficient`; a metabolite `compartment, formula, charge, reactions: [id]`; a gene `reactions: [id]` |
| `fba` | `{objective, fluxes}`; with `--summary`, `{objective, uptake: [{metabolite, reaction, rate, carbons, carbon_share}], secretion: […]}` |
| `pfba` | `{objective, fluxes, total_flux}` |
| `fva` | `{objective, fraction, ranges: {id: [min, max]}}` |
| `delete` | `{wild_type, deletions: [{ids: [id], objective, relative, lethal}]}` |
| `sample` | `{reactions: [id], samples: [[flux per reaction]]}` |
| `envelope` | `{target, x: [id], carbon_sources: [id], points: [{x: [value], minimum, maximum, carbon_yield_minimum, carbon_yield_maximum}]}` |
| `plane` | `{x: [id, id], points: [{x: [value, value], objective, slopes: [number, number]}]}` |
| `medium` | `{growth, media: [{total, components, uptakes: {exchange: rate}}]}` |
| `check` | `{model, score, checks: [{id, title, verdict, score, summary, items: [text]}]}` |
| `gapfill` | `{solutions: [[reaction id]]}` |
| `optknock` | `{knockouts: [id], growth, production, guaranteed}` |
| `community` | `{growth, abundances: {member: fraction}}` |
| `fastcc` | `{consistent: [id], reactions}` |
| `fastcore` | `{kept: [id], reactions}` |
| `dfba` | `{points: [{time, biomass, growth, concentrations: {exchange: mM}}]}` |
| `eflux` | `{objective, fluxes, genes: {with_data, missing, unknown_ids}}` |
| `gimme` | `{objective, fluxes, threshold, inconsistency, used_below_threshold, genes}` |
| `imat` | `{objective, fluxes, low, high, score, optimal, high_reactions, low_reactions, active, inactive, genes}` |
| `convert` | `{wrote, reactions, metabolites, genes}` |

An error is `{error: {…}}` instead, described below.


## Errors

Errors go to stderr with a `help:` line where fluxome can suggest something:

```text
$ fluxome fva e_coli_core.xml pkg
error: no reaction "pkg"
  help: did you mean "PGK"?
```

With `--json`, an error is also written to stdout as JSON, so a program reading stdout always gets JSON:

```text
$ fluxome fba e_coli_core.xml --objective ACK --json
{"error":{"kind":"not_found","message":"no reaction \"ACK\" (did you mean \"ACKr\"?)","id":"ACK","suggestion":"ACKr"}}
```

`kind` is `not_found` (with `id` and `suggestion`, which may be `null`), `infeasible`, `unbounded`, `usage` or `error`. File I/O errors also include `path` and `os_error`. The latter is the native operating system error code or `null` when no code is available.

The exit status tells the cases apart:

| Status | Means |
|---|---|
| 0 | success |
| 1 | an error: a missing file, an unknown id, a bad value |
| 2 | a usage error: an unknown option or a missing argument |
| 3 | no optimum: the problem is infeasible (no flux distribution satisfies the bounds, e.g. after a lethal knockout) or unbounded |

In a terminal, a long analysis (FVA, deletion scans, envelopes, sampling) shows its progress on stderr after a second, such as `1140 of 2248 (50%)`, and clears it before writing results. Nothing is shown when stderr is not a terminal.

Warnings from reading the model also go to stderr, at most five of them followed by a count, so they never mix with the results.

## Examples

The most acetate the cell can secrete, ignoring growth:

```text
$ fluxome fba e_coli_core.xml --objective EX_ac_e --tsv | head -1
# objective	19.999999999999996
```

Converting SBML to JSON, for tools that read JSON or to see the model as fluxome reads it:

```sh
fluxome convert model.xml model.json
fluxome convert model.json model.xml     # SBML Level 3 with fbc, as cobrapy writes it
fluxome convert Recon3D.mat Recon3D.json # from the COBRA Toolbox
fluxome convert model.json model.mat     # to the COBRA Toolbox
```
