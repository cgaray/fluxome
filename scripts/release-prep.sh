#!/usr/bin/env bash
# Releases build against feasible from crates.io, not the ../feasible
# checkout, so the wheels hold the same solver as the published crates.
# On a tag, checks that it (e.g. v0.1.0) matches the version.
set -euo pipefail
cd "$(dirname "$0")/.."
version=$(sed -n '/^\[workspace.package\]/,/^\[/s/^version = "\(.*\)"/\1/p' Cargo.toml)
if [ "${GITHUB_REF_TYPE:-}" = tag ] && [ "$GITHUB_REF_NAME" != "v$version" ]; then
  echo "tag $GITHUB_REF_NAME does not match version $version in Cargo.toml" >&2
  exit 1
fi
sed -i.bak 's|^feasible = { path = "../feasible", version = "\([^"]*\)" }|feasible = "\1"|' Cargo.toml
rm Cargo.toml.bak
grep -q '^feasible = "' Cargo.toml || { echo "Cargo.toml: feasible dependency not rewritten" >&2; exit 1; }
