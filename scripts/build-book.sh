#!/usr/bin/env bash
set -eo pipefail

# mdBook silently renders an empty snippet for a missing named anchor.
python3 - <<'PY'
import re
from pathlib import Path

for page in Path("book/src").rglob("*.md"):
    for name, anchor in re.findall(r'(?<!\\)\{\{#include\s+([^}:]+):([a-zA-Z_][\w-]*)\s*}}', page.read_text()):
        source = (page.parent / name).read_text()
        tag = re.escape(anchor)
        if not re.search(rf'ANCHOR:\s*{tag}\s*$.*?ANCHOR_END:\s*{tag}\s*$', source, re.M | re.S):
            raise SystemExit(f"{page}: missing anchor {anchor} in {name}")
PY

# A missing file can log an error while mdBook exits successfully.
MDBOOK_LOG=info mdbook build book "$@" 2>&1 | awk '{ print } $1 == "ERROR" { failed = 1 } END { exit failed }'
