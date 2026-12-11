#!/usr/bin/env bash
# On a tag, checks that it (e.g. v0.1.0) matches the version in Cargo.toml.
set -euo pipefail
cd "$(dirname "$0")/.."
version=$(sed -n '/^\[workspace.package\]/,/^\[/s/^version = "\(.*\)"/\1/p' Cargo.toml)
if [ "${GITHUB_REF_TYPE:-}" = tag ] && [ "$GITHUB_REF_NAME" != "v$version" ]; then
  echo "tag $GITHUB_REF_NAME does not match version $version in Cargo.toml" >&2
  exit 1
fi
