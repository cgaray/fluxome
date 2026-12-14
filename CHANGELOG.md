# Changelog

Changes that matter to people using fluxome: the library, the `fluxome`
command and the Python package. A release's GitHub notes start with its
section here.

## 0.2.6 - 2026-12-13

- Repeated coefficients in reactions, constraints and solver objectives now retain small contributions when larger terms cancel. If your inputs contain repeated terms, rebuild from the original data and rerun the analysis. Reloading a model saved after a coefficient was lost cannot restore it.

## 0.2.5 - 2026-12-13

### Fixed

- Sampling with a zero objective fraction now covers the whole feasible
  space, including reverse fluxes, just like FVA. Omit the fraction or
  pass zero for unrestricted sampling.
- Sample means, standard deviations and quantiles are more accurate for
  extreme values and nearly cancelling fluxes (#67).
- JSON, SBML and MAT conversions preserve more model metadata and
  references. Readers reject truncated XML and damaged compressed data
  (#62–66).
- Python callbacks handle errors without panicking. File errors retain
  their details, and Python type hints reflect caller-supplied defaults
  (#60–61).

### Changed

- Exports warn about information the selected format cannot represent.
  Rust callers can inspect potential losses with `write_warnings` (#64).
- TSV output quotes fields containing tabs, quotes or line breaks (#62).

## 0.2.4 - 2026-12-13

### Fixed

- Failed ID edits now restore the original IDs by position, keeping lookups
  consistent after duplicate IDs or panic unwinding. Other field edits and
  changes to item order are not rolled back (#58).
- CLI usage errors in JSON now include the missing arguments and usage
  instructions (#57).

### Changed

- Cloned indexes share immutable ID strings to reduce memory use (#58).
- Rust's `io::read_bytes` reads uploaded files and returns warnings. The
  playground uses the same decoder as the native library (#57).
- Python type declarations now reflect the extension's constructors,
  copy methods and positional-only arguments (#57).

## 0.2.3 - 2026-12-12

### Fixed

- A failed write now leaves the previous file intact, including when
  converting a file in place. Replacing a file preserves its ordinary Unix
  permission bits (#55).
- The CLI now reports usage errors without panicking when an argument
  contains non-UTF-8 bytes or the JSON output pipe is closed (#55).

## 0.2.2 - 2026-12-11

### Fixed

- pFBA at `fraction = 1` (the default) keeps the objective at its optimum,
  not 1e-9 below it. pFBA spent that slack on extra routes carrying ~1e-7,
  which changed which reactions are active (#51). FVA, GIMME, geometric FBA
  and sampling at `fraction = 1` are exact too; loopless FVA keeps the
  tolerance.

## 0.2.1 - 2026-12-11

### Fixed

- An equation naming `x[c]` in a model whose metabolite ids contain
  brackets (COBRA Toolbox and RAVEN exports, e.g. iEK1011_2.0) uses that
  metabolite instead of adding a disconnected `x_c`, in `Model::reaction`
  and Python's `add_reaction` (#47).

## 0.2.0 - 2026-12-11

### Breaking

- A `Model`'s lists are private: read them with `reactions()`,
  `metabolites()`, `genes()`, `constraints()` and `compartments()`, and
  change fields through `reactions_mut()` and the like. Editing the lists
  directly could leave the id lookups stale: after removing a reaction,
  `PFL` could look up as another reaction (#42).
- `fva --json` names the optimum `objective`, like the other commands, not
  `optimum` (#39).
- Naming a reaction twice in an objective is an error instead of adding the
  coefficients, in the library, the CLI and Python (#40).

### Added

- `fluxome find MODEL TEXT` searches reaction, metabolite and gene ids and
  names; `fluxome show MODEL ID...` gives equations, bounds, gene rules and
  the reactions a metabolite or gene takes part in (#39).
- Tab completion for bash, zsh and fish, including the ids of the model on
  the command line; Homebrew installs it (#39).
- `--bounds REACTION=LO:HI` and `--knockout GENE|REACTION` for every command
  (#38).
- With `--json`, errors are also written to stdout as JSON; exit status 3
  means infeasible or unbounded (#39).
- Progress on stderr for long analyses in a terminal, and examples in every
  command's `--help` (#40).
- `fluxome::progress::get()` reports how far the running analysis has come
  (#40).
- `Model::set_bounds` sets checked bounds, and `Model::without` knocks out
  genes and reactions together (#42).

### Fixed

- Errors instead of solver panics for numbers set directly on a model (#36),
  and instead of confusing answers for ambiguous inputs (#37).
- Negative values for numeric options, such as `imat --low -1` (#40).
- Did-you-mean suggestions catch swapped letters (`PKF`) and partial ids
  (`EX_o2`) (#39).
- The playground: crashes, wrong objectives and the phone layout (#35).

## 0.1.1 - 2026-12-11

- A browser playground, published with the book on GitHub Pages.

## 0.1.0 - 2026-12-11

- First release: the `fluxome` crate, the `fluxome` command and the Python
  package.
