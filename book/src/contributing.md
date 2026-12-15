# Contributing

## Layout

| Path | Contents |
|---|---|
| `crates/fluxome` | the library |
| `crates/fluxome/examples` | runnable examples; the book's code samples are included from them |
| `crates/fluxome/tests` | integration tests, with BiGG's `e_coli_core` in `tests/data` |
| `crates/fluxome-cli` | the `fluxome` command |
| `crates/fluxome-py` | the Python bindings (PyO3, built with [maturin](https://www.maturin.rs)) |
| `book` | this book ([mdBook](https://rust-lang.github.io/mdBook/)) |

fluxome uses the [feasible](https://github.com/cgaray/feasible) solver from crates.io. To try fluxome against a local checkout of feasible, add a `[patch.crates-io]` section to `Cargo.toml` (`feasible = { path = "../feasible" }`), and leave it out of commits.

## Checks

```sh
cargo install typos-cli --locked      # once, if typos is missing
git config core.hooksPath .githooks   # opt in once per clone
python3 scripts/check.py              # run both hook stages
cargo test --workspace --release --locked
mdbook build book                     # or: mdbook serve book --open
```

Run `python3 scripts/check.py pre-commit` for Python script checks, workspace
formatting and spelling. Run `python3 scripts/check.py pre-push` for locked
Clippy checks on the workspace and the Python bindings. CI runs both stages
on Linux and tests the optional HiGHS and GLPK backends separately.
CI also runs the examples, Python tests and minimum Rust version check (1.88).
A weekly job tests the newest compatible dependencies. Release smoke tests
cover Linux, macOS and Windows.

## File verification

Run `python3 scripts/verify.py io` on macOS or Linux for file safety and the
JSON, MAT and SBML conversion matrix. The driver builds the locked release CLI
and installs independent readers with uv or a local Python virtual environment.
Use `--case missing-charge` for the compressed MAT round trip or
`--case write-failure` for the Unix file-safety suite.

Each run prints its directory under `target/verify/io/`. Start with `report.md`.
For conversion failures, inspect the first mismatch in `semantic-diff.json`
or the reader traceback in `readers.log`. CI retains the files for seven days.

## Python bindings

```sh
pip install maturin && maturin develop --release -m crates/fluxome-py/Cargo.toml
pip install pytest numpy pandas && pytest crates/fluxome-py/tests
```

The bindings are behind the crate's `python` feature, which maturin turns on (`pyproject.toml`). Without it the crate is empty, so `cargo test --workspace` needs neither Python nor PyO3. `crates/fluxome-py/bench/bench_cobra.py` times fluxome against cobrapy and checks that the answers agree; the results are in [Python](python.md).

## The playground

`playground/` is the [browser playground](https://cgaray.github.io/fluxome/): fluxome compiled to WebAssembly (`playground/wasm`, a JSON-in, JSON-out module) behind a static page (`playground/site`) that runs it in a Web Worker. To try it locally:

```sh
rustup target add wasm32-unknown-unknown
cargo build --release --target wasm32-unknown-unknown --manifest-path playground/wasm/Cargo.toml
node playground/smoke.mjs playground/wasm/target/wasm32-unknown-unknown/release/fluxome_wasm.wasm
mkdir -p /tmp/site && cp playground/site/* crates/fluxome/tests/data/e_coli_core.json playground/wasm/target/wasm32-unknown-unknown/release/fluxome_wasm.wasm /tmp/site/
python3 -m http.server -d /tmp/site
```

The `Pages` workflow builds it with the book on every change to `main` and publishes both to GitHub Pages.

## CI and releases

`ci.yml` runs on pull requests, on pushes to `main` and weekly: the checks above, plus spelling, the HiGHS backend and the Python bindings.

Prepare a release from the repository root with `python3 scripts/bump-version.py 0.2.4 "Describe the change."` Substitute the new version and a user-facing note. If `CHANGELOG.md` already has a populated `## Unreleased` section, omit the note. The command updates the manifest, three lockfiles and dated release notes locally using Cargo’s offline cache.

Review the diff and merge it through a pull request. Push the matching `vX.Y.Z` tag on the merged commit to publish the Python packages to PyPI, both Rust crates to crates.io and the CLI archives to GitHub Releases and Homebrew. A manual run of `release.yml` builds the packages without publishing.

## Writing for the book

- Code in the book comes from `crates/fluxome/examples`, included with anchors (`// ANCHOR: name` … `// ANCHOR_END: name` and `\{{#include ../../crates/fluxome/examples/x.rs:name}}`). CI compiles and runs the examples, so the book's code always builds. When an example's output changes, update the output shown in the book.
- Prefer real models and real numbers to made-up ones.
- Say what is verified and what isn't. A claim that rests on a reference value (cobrapy, a paper) names the source.

## Tests

Tests check results against independent reference values: cobrapy's growth rate, pFBA total flux and essential genes on `e_coli_core`, and small networks whose answers can be worked out by hand. A new analysis needs both kinds.

`tests/properties.rs` checks rules that hold for every model on a few hundred random small networks (with [proptest](https://proptest-rs.github.io/proptest/)): every format writes and reads back the same model, optima come with duals that prove them, FVA ranges contain the optimum, deletions never raise it (when every flux may be zero), pFBA keeps the optimum with no more total flux, and a deletion scan agrees with deleting the same genes from the model. A new analysis should add the rules it must obey.

## Fuzzing

`fuzz/` fuzzes the model readers (COBRA JSON, SBML, MATLAB) and the text parsers (reaction equations, gene rules, formulas) with [cargo-fuzz](https://rust-fuzz.github.io/book/cargo-fuzz.html): no input may panic, and a model that reads must write back and read again. The `Fuzz` workflow runs each target for 5 minutes every week; to run one yourself (nightly Rust and `cargo install cargo-fuzz`):

```sh
fuzz/run.sh json 300        # or sbml, mat, text; crashes land in fuzz/artifacts
```
