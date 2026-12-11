#!/usr/bin/env bash
# Fuzzes one target for a while: fuzz/run.sh json|sbml|mat|text [seconds]
# The corpus starts from the test models (tests/data) and grows in
# fuzz/corpus/<target>; a crash or a failed check lands in fuzz/artifacts.
# Needs nightly Rust (or FUZZ_TOOLCHAIN=<toolchain>) and cargo-fuzz
# (cargo install cargo-fuzz).
set -euo pipefail
cd "$(dirname "$0")"
target=${1:?usage: fuzz/run.sh json|sbml|mat|text [seconds]}
seconds=${2:-60}
data=../crates/fluxome/tests/data
mkdir -p "corpus/$target"
case $target in
  json) cp "$data"/*.json "corpus/$target/" ;;
  sbml) cp "$data"/*.xml "corpus/$target/" ;;
  mat) cp "$data"/*.mat "corpus/$target/" ;;
  text) cp text-seeds/* "corpus/$target/" ;;
  *) echo "unknown target $target" >&2; exit 2 ;;
esac
cargo "+${FUZZ_TOOLCHAIN:-nightly}" fuzz run -O "$target" "corpus/$target" -- \
  -max_total_time="$seconds" -rss_limit_mb=2048 -timeout=10
