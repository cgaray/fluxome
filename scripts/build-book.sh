#!/usr/bin/env bash
set -eo pipefail

# mdBook can exit successfully even when an included file is missing.
mdbook build book "$@" 2>&1 | awk '{ print } /ERROR/ { failed = 1 } END { exit failed }'
