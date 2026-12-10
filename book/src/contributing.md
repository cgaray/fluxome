# Contributing

## Layout

| Path | Contents |
|---|---|
| `crates/fluxome` | the library |
| `crates/fluxome/examples` | runnable examples; the book's code samples are included from them |
| `crates/fluxome/tests` | integration tests, with BiGG's `e_coli_core` in `tests/data` |
| `crates/fluxome-cli` | the `fluxome` command |
| `book` | this book ([mdBook](https://rust-lang.github.io/mdBook/)) |

fluxome depends on the [feasible](https://github.com/cgaray/feasible) solver by path, `../feasible`, so keep both checkouts side by side.

## Checks

```sh
git config core.hooksPath .githooks   # once per clone
cargo test --release                  # tests are slow in debug builds
cargo clippy --workspace --all-targets -- -D warnings
cargo fmt -p fluxome -p fluxome-cli
mdbook build book                     # or: mdbook serve book --open
```

The hooks run `cargo fmt --check` and [typos](https://github.com/crate-ci/typos) (if installed) on commit, and clippy on push. CI runs the same checks, plus tests on Linux, macOS and Windows, a check on the minimum Rust version (1.88), [cargo-deny](https://github.com/EmbarkStudios/cargo-deny) for licenses and advisories, and the examples. It checks out feasible next to fluxome, so the path dependency resolves the same way.

Use `cargo fmt -p fluxome -p fluxome-cli`, not `cargo fmt --all`: `--all` also reformats path dependencies, which would touch feasible.

## Writing for the book

- Code in the book comes from `crates/fluxome/examples`, included with anchors (`// ANCHOR: name` … `// ANCHOR_END: name` and `\{{#include ../../crates/fluxome/examples/x.rs:name}}`). CI compiles and runs the examples, so the book's code always builds. When an example's output changes, update the output shown in the book.
- Prefer real models and real numbers to made-up ones.
- Say what is verified and what isn't. A claim that rests on a reference value (cobrapy, a paper) names the source.

## Tests

Tests check results against independent reference values: cobrapy's growth rate, pFBA total flux and essential genes on `e_coli_core`, and small networks whose answers can be worked out by hand. A new analysis needs both kinds.
