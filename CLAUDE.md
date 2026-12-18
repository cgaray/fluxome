# CLAUDE.md

fluxome: a Rust toolkit for constraint-based metabolic modeling, with a CLI, Python bindings and an MCP server, published to crates.io and PyPI. The GitHub repo is `cgaray/fluxome`; this folder may be named `met-rs`. `book/src/contributing.md` has the layout and the longer procedures.

## Checks

```sh
git config core.hooksPath .githooks          # once per clone
python3 scripts/check.py                     # formatting, spelling, then locked Clippy (both hook stages)
cargo test --workspace --release --locked
python3 scripts/verify.py io                 # after touching file reading or writing; report in target/verify/io/
```

A change is done when the first two pass. CI runs more than a plain local run does:

- The HiGHS and GLPK backends are tested separately (`--features highs`, `--features glpk`; GLPK needs `libglpk-dev`).
- The Python bindings are built with maturin and tested with pytest and mypy's stubtest, so a change to the Python API needs its type stubs updated.
- Exported files must be byte-identical on Linux and Windows (`scripts/export-digest.py`).
- The MSRV in `Cargo.toml`, and a weekly run on the newest dependencies.

## What matters here

- People use the results in research, so a wrong flux, objective or status returned without an error is the worst outcome. Bad input should give an error, not a panic.
- Writing a file must not damage what was there before; `scripts/verify.py io` covers this.
- `unsafe` is denied everywhere except the HiGHS and GLPK bridges in `crates/fluxome/src/solver/`.
- The solver is `feasible` from crates.io. To try a local checkout, add a `[patch.crates-io]` section and leave it out of commits.
- The book's code samples are included from `crates/fluxome/examples`, so change the example, not the book.

## Releases

`main` takes changes only through a pull request with the required checks green. `v*` tags publish to crates.io and PyPI, and a published version can't be replaced. Use `scripts/release-prep.sh` to prepare one, then leave the tag to the user unless they ask for it.
