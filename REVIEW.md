# Review instructions

Failure in this repo means a model analysis returns a wrong flux, objective or status without an error, or a write damages a user's model file. That's always Important.

- A claim about behavior needs a file and a line as evidence.
- If a bug is part of a pattern, say so, so every case gets fixed.
- When model reading or writing changes (SBML, JSON, MAT), check that ids, bounds, charges and gene rules survive a round trip, and that a failed write leaves the existing file intact. Ids with brackets such as `x[c]` have broken before.
- When an analysis changes (FBA, pFBA, FVA, deletions), check the result against a case with a known answer. pFBA has returned a slightly non-optimal objective before.
- Input the library can't handle (non-finite coefficients, inverted bounds, a missing file) should return an error. A panic reachable from the public API, the CLI or Python is Important.
- A change to the Python API needs matching type stubs and a test.
- A statement in the README or book about speed or agreement with another tool needs a measurement in the repo.
- Skip `Cargo.lock`, generated files, and anything CI already checks: formatting, spelling, Clippy, MSRV.
- Style and naming are a Nit. Report five of those at most.
