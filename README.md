# fluxome

Constraint-based metabolic modeling in Rust, with a command line and Python bindings. It's fast: FVA of iML1515 in about 1 s (cobrapy: 54 s), every gene pair of iML1515 (1.15 million) in about 34 s (cobrapy: about 2 hours), and the same answers. It runs on the pure-Rust [feasible](https://github.com/cgaray/feasible) LP/MILP solver, or optionally HiGHS. 

- **Models:** read and write SBML (L2 COBRA, L3 fbc v1–v3, groups), COBRA JSON and COBRA Toolbox `.mat`, gzipped or not. Build models from reaction equations. Gene rules, extra linear constraints.
- **Analyses:**
  - FBA, pFBA, FVA, loop removal, exchange summaries, flux sampling (OptGP);
  - single and double gene/reaction deletions with FBA, linear MOMA or ROOM;
  - production envelopes, phenotype phase planes, minimal media, gap-filling, dynamic FBA;
  - expression integration: E-Flux, GIMME, iMAT.
- **Quality:** memote-style checks covering mass and charge balance, stoichiometric consistency, energy-generating cycles, biomass, blocked reactions and dead ends.
- **Every analysis** is a method with a small builder (`model.fva().fraction(0.9).run()?`), takes ids everywhere, and has a `fluxome <command>` on the command line. Unknown ids suggest the closest one.

See the [book](book/src/introduction.md), especially [Performance](book/src/performance.md) and [Python](book/src/python.md).

```sh
git config core.hooksPath .githooks       # once per clone: fmt + typos on commit, clippy on push
cargo test --release                       # the test suite (e_coli_core, toy networks)
cargo run --release -p fluxome-cli -- fba MODEL            # also: info, pfba, fva, sample, delete, check, gapfill, envelope, plane, medium, eflux, gimme, imat, dfba, convert
cargo run --release -p fluxome-cli -- check MODEL          # quality report
mdbook serve book --open                                  # the user guide
cd crates/fluxome-py && maturin develop --release         # the Python package
```

| Path | Contents |
|---|---|
| `crates/fluxome` | The library. |
| `crates/fluxome-py` | Python bindings (PyO3, built with maturin): `import fluxome`. See [Python](#python-cratesfluxome-py). |
| `crates/fluxome-cli` | The `fluxome` binary: `fluxome <command> MODEL`. It prints tables in a terminal, TSV when piped (or with `--tsv`), and JSON with `--json`; warnings and errors go to stderr. |
| `crates/fluxome/tests/data` | BiGG `e_coli_core` (.json, .xml), downloaded from bigg.ucsd.edu. |
| `book` | The user guide (mdBook): `mdbook serve book`. The capability survey is `book/src/design/capabilities.md`. |

## CI (`.github/workflows/ci.yml`)

On pull requests, pushes to `main` and weekly, with feasible's `main` checked out next to this repository (the `../feasible` path dependency): fmt, clippy, rustdoc, tests, examples and a CLI smoke test on Linux; spelling; the HiGHS backend; the Python bindings. After feasible changes, run `cargo update -p feasible`.

**`release.yml`** runs on a `v*` tag: wheels for Linux, macOS and Windows and an sdist go to PyPI, and `fluxome` and `fluxome-cli` to crates.io, all built against feasible from crates.io (`scripts/release-prep.sh`). Run it by hand to build the wheels without publishing.

**Git hooks** (`.githooks/`, enabled with `git config core.hooksPath .githooks`): `pre-commit` runs `cargo fmt --check` and, if installed, `typos`; `pre-push` runs clippy.

## Library (`crates/fluxome`)

```rust
let model = fluxome::read("e_coli_core.xml")?;
let sol = model.fba()?;
println!("{} {}", sol.objective, sol["EX_glc__D_e"]);
let ranges = model.fva().fraction(0.9).reactions(["PGI", "PFK"]).run()?;
let essential: Vec<String> = model.deletions().run()?.lethal(0.01).map(|d| d.to_string()).collect();

let mut toy = fluxome::Model::new("toy");
toy.reaction("uptake", "-> A")?.upper(10.0);
toy.reaction("convert", "2 A <=> B")?.rule("g1 or g2")?;
toy.reaction("export", "B ->")?;
toy.maximize("export")?;
```

- **Ids:** everything that names an entity takes its id or index (`Key`). An unknown id gives `Error::NotFound` with the closest id as a suggestion.
- **`Model`:** metabolites, reactions, genes, compartments and constraints, kept in public vectors.
  - `reaction(id, equation)` parses `->`, `<-` and `<=>`, coefficients, and `fluxome[c]` compartments. It adds missing metabolites and returns a `ReactionMut` for chaining `.bounds(range)`, `.rule(..)`, `.name(..)` and so on.
  - `constrain(id, terms, range)` adds linear rows beyond mass balance.
  - Rules are `gpr::Gpr` trees over gene indices.
- **`io`:**
  - COBRA JSON, read and write, keeping the file's order. Constraints are an extension: a top-level `constraints` list, omitted when empty.
  - SBML read: L2 COBRA notes, plus L3 fbc v1, v2 and v3 (bounds, `geneProductAssociation`, objectives, user-defined constraints) and groups (subsystems).
  - SBML write: L3V1 fbc v2 as cobrapy writes it (fbc v3 when the model has constraints), with groups, annotations and SBO terms; models round-trip.
  - SBML ids are cleaned up as cobrapy does (strip `R_`/`M_`/`G_`, decode `__NN__`). Ids that would collide keep their original form, with a warning.
  - COBRA Toolbox MATLAB files (`.mat`, v5–v7, compressed or not; not v7.3/HDF5), read and write, in pure Rust: the model struct's fields, annotations, and coupling constraints (`C`, `d`, `dsense`). `atp[c]` metabolite ids become `atp_c`.
- **Analyses (methods of `Model`):**
  - `fba()` → `Solution`, indexable by id;
  - `pfba()` → `Solution`, with `total_flux()`;
  - `fva()` → `FvaResult`;
  - `deletions()` → `DeletionResult`, with `.reactions()`, `.only(..)`, `.pairs()` and `lethal(t)`;
  - `sample(n)` → `Samples` (OptGP), with `.fraction(..)`, `.thinning(..)`, `.seed(..)`; indexable by id, with `mean`, `std_dev`, `quantile`;
  - `eflux(&expr)`, `gimme(&expr)` and `imat(&expr)` fit fluxes to gene expression (`Expression`), returning a `Solution`, `GimmeResult` and `ImatResult`;
  - `envelope(target)` → `EnvelopeResult` (production envelope), with `.x([..])`, `.points(n)`; rows of x, min, max and carbon yield;
  - `phase_plane(x, y)` → `PhasePlaneResult`: the optimum, slopes and shadow prices over a 2-D grid;
  - `minimal_medium()` → `Medium`, with `.growth(..)`, `.minimize_components()` (MILP), or `.alternatives(k)`.

  Everything but `fba` is configured with builder methods before `.run()`. FVA, deletions and sampling run in parallel. The objective cutoff relaxes the optimum by a relative 1e-9, so that fraction = 1 stays feasible.
- **`FluxProblem` (`model.problem()`):** the LP kept between solves.
  - Rows are the mass balances followed by the constraints; columns are the reactions, then any added columns.
  - It warm-starts from the last basis. Adding rows or columns discards that basis, because feasible accepts only a basis of the same shape.
  - It validates bounds before passing them to feasible, which panics on invalid bounds.

## Python (`crates/fluxome-py`)

`import fluxome` gives the library to Python, with an API close to cobrapy's. Build it into a virtualenv with [maturin](https://www.maturin.rs) (Python 3.9+, one abi3 wheel for all versions):

```sh
pip install maturin && maturin develop --release -m crates/fluxome-py/Cargo.toml
pip install pytest numpy pandas && pytest crates/fluxome-py/tests     # the Python test suite
```

```python
import fluxome

model = fluxome.read("e_coli_core.xml")
sol = model.fba()                                    # Solution: sol.objective, sol["PGK"], sol.fluxes
model.reactions["EX_o2_e"].lower_bound = -5          # handles write through to the model
model.add_reaction("PGK2", "3pg_c + atp_c <=> 13dpg_c + adp_c", bounds=(-1000, 1000), rule="b2926")
ranges = model.fva(["PGI", "PFK"], fraction=0.9)     # {id: (min, max)}, .to_pandas()
essential = [d.id for d in model.deletions().lethal()]
samples = model.sample(1000, fraction=0.9).to_numpy()
with model:                                          # changes are undone on exit
    model.objective = "ATPM"
```

- Analyses are methods with the Rust builder settings as keyword arguments: `fba`, `pfba(fraction=)`, `fva(reactions=, fraction=)`, `deletions(genes=, reactions=, pairs=, method="fba"|"moma"|"room")`, `sample(n, thinning=, seed=, fraction=)`, `moma`, `room`, `remove_loops`, `summary`, `check`; each takes `solver="feasible"|"highs"`.
- They release the GIL while solving, and FVA, deletions and sampling use every core.
- Unknown ids raise `KeyError` with the closest id; no optimum raises `fluxome.Infeasible` or `fluxome.Unbounded` (subclasses of `fluxome.SolverError`).
- numpy and pandas are optional (`to_numpy()`, `to_pandas()`).
- The bindings are behind the crate's `python` feature, which maturin enables (`pyproject.toml`). Without it the crate is empty, so `cargo test --workspace` needs neither Python nor PyO3. (`default-members` wouldn't do: `--workspace` builds every member.)
- `crates/fluxome-py/bench/bench_cobra.py` compares read, FBA, FVA and deletions with cobrapy. The user guide's [Python chapter](book/src/python.md) has the results and a cobrapy-to-fluxome cheat sheet.

## Verified

- **e_coli_core** (JSON and SBML read identically):
  - 95 reactions, 72 metabolites, 137 genes.
  - Growth 0.8739215, pFBA total flux 518.42209, as in cobrapy.
  - FVA ranges contain the pFBA fluxes; gapA (b1779) is lethal.
- **eflux Dataset S1** (patched): loads with 874 metabolites, 1,108 reactions and 776 genes; growth 0.0016828, matching eflux's 0.0017/h.

## Roadmap

See [the book](book/src/roadmap.md).
