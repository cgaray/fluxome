# fluxome

[![CI](https://github.com/cgaray/fluxome/actions/workflows/ci.yml/badge.svg)](https://github.com/cgaray/fluxome/actions/workflows/ci.yml)
[![crates.io](https://img.shields.io/crates/v/fluxome.svg)](https://crates.io/crates/fluxome)
[![docs.rs](https://docs.rs/fluxome/badge.svg)](https://docs.rs/fluxome)
[![PyPI](https://img.shields.io/pypi/v/fluxome.svg)](https://pypi.org/project/fluxome/)
[![Release](https://img.shields.io/github/v/release/cgaray/fluxome)](https://github.com/cgaray/fluxome/releases)
[![Playground](https://img.shields.io/badge/playground-try%20in%20browser-2ea44f.svg)](https://cgaray.github.io/fluxome/)
[![License](https://img.shields.io/badge/license-MIT%20OR%20Apache--2.0-blue.svg)](https://github.com/cgaray/fluxome/blob/main/LICENSE-MIT)

Constraint-based metabolic modeling (FBA and friends) in Rust, with a command line and Python bindings. It reads SBML, COBRA JSON and COBRA Toolbox `.mat` models, gives the same answers as cobrapy, and is much faster: FVA of iML1515 in about 1 s (cobrapy: 54 s), and all 1.15 million gene pairs of iML1515 in about 34 s (cobrapy: about 2 hours). It solves its LPs with the pure-Rust [feasible](https://github.com/cgaray/feasible) solver, or optionally with HiGHS or GLPK.

```rust
let model = fluxome::read("e_coli_core.xml")?;
let growth = model.fba()?.objective;
let ranges = model.fva().fraction(0.9).run()?;
let essential: Vec<_> = model.deletions().run()?.lethal(0.01).collect();
```

```sh
fluxome fba e_coli_core.xml
fluxome fva e_coli_core.xml --fraction 0.9
fluxome delete e_coli_core.xml --json
```

```python
import fluxome
model = fluxome.read("e_coli_core.xml")
essential = [d.id for d in model.deletions().lethal()]
```

Also: pFBA, flux sampling, MOMA and ROOM, gap-filling, production envelopes, minimal media, E-Flux, GIMME and iMAT, FASTCORE, OptKnock, SteadyCom, dynamic FBA, and memote-style quality checks.

## Install

```sh
cargo add fluxome                    # the library
brew install cgaray/tap/fluxome      # the command line, or: cargo install fluxome-cli
pip install fluxome                  # Python 3.9+
```

Prebuilt binaries for Linux, macOS and Windows are on the [releases page](https://github.com/cgaray/fluxome/releases).

## Documentation

- [Playground](https://cgaray.github.io/fluxome/): FBA, FVA, deletions and more on your own model, in the browser
- [User guide](https://cgaray.github.io/fluxome/book/), with [the command line](https://cgaray.github.io/fluxome/book/cli.html), [Python](https://cgaray.github.io/fluxome/book/python.html) and [performance](https://cgaray.github.io/fluxome/book/performance.html)
- [API reference](https://docs.rs/fluxome) (docs.rs)
- [Contributing](https://cgaray.github.io/fluxome/book/contributing.html)

## License

MIT or Apache-2.0, at your option.
