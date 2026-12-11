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

fluxome depends on the [feasible](https://github.com/cgaray/feasible) solver by path, `../feasible`, so keep both checkouts side by side. After feasible changes, run `cargo update -p feasible`.

## Checks

```sh
git config core.hooksPath .githooks   # once per clone
cargo test --release                  # tests are slow in debug builds
cargo clippy --workspace --all-targets -- -D warnings
cargo fmt -p fluxome -p fluxome-cli
mdbook build book                     # or: mdbook serve book --open
```

The hooks run `cargo fmt --check` and [typos](https://github.com/crate-ci/typos) (if installed) on commit, and clippy on push. CI runs the same checks on Linux, plus the tests, the examples, the Python tests, the HiGHS and GLPK builds, and a check on the minimum Rust version (1.88). Once a week it also tests with every crate updated to its newest compatible version. CI checks out feasible next to fluxome, so the path dependency resolves the same way. The release workflow builds and smoke-tests on Linux, macOS and Windows.

Use `cargo fmt -p fluxome -p fluxome-cli`, not `cargo fmt --all`: `--all` also reformats path dependencies, which would touch feasible.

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

`release.yml` runs on a `v*` tag matching the version in `Cargo.toml`. It publishes the wheels and sdist to PyPI, `fluxome` and `fluxome-cli` to crates.io, and the command-line binaries to a GitHub release and the Homebrew tap, all built against feasible from crates.io (`scripts/release-prep.sh`). Run it by hand to build everything without publishing. Before tagging, rename `CHANGELOG.md`'s Unreleased section to the version and date (`## 0.2.0 - 2026-12-20`): the release notes start with it.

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
