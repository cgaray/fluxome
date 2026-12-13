"""Prepare a local release diff. Publishing still requires a separate tag push."""

import argparse
import os
import re
import subprocess
from datetime import date
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("version", help="new version, e.g. 0.2.4")
parser.add_argument("note", nargs="?", help="release note when CHANGELOG.md has no Unreleased section")
args = parser.parse_args()

os.chdir(Path(__file__).resolve().parents[1])
manifest = Path("Cargo.toml")
changelog = Path("CHANGELOG.md")
locks = [Path("Cargo.lock"), Path("fuzz/Cargo.lock"), Path("playground/wasm/Cargo.lock")]
original = {path: path.read_bytes() for path in [manifest, changelog, *locks]}
cargo = original[manifest].decode()
log = original[changelog].decode()


def version(text):
    if not re.fullmatch(r"(?:0|[1-9][0-9]*)(?:\.(?:0|[1-9][0-9]*)){2}", text):
        parser.error(f"expected X.Y.Z, got {text!r}")
    return tuple(map(int, text.split(".")))


current = re.search(r'^version = "([^"]+)"$', cargo, re.M).group(1)
if version(args.version) <= version(current):
    parser.error(f"version must be newer than {current}")
cargo, count = re.subn(
    rf'^(version = |fluxome = .*version = )"{re.escape(current)}"',
    rf'\g<1>"{args.version}"', cargo, flags=re.M,
)
if count != 2:
    parser.error("expected matching workspace and fluxome dependency versions")

heading = f"## {args.version} - {date.today().isoformat()}"
first = log.index("\n## ") + 1
if log.startswith("## Unreleased\n", first):
    if args.note or not log[first + len("## Unreleased"):].split("\n## ", 1)[0].strip():
        parser.error("put the release notes in the existing Unreleased section")
    log = log.replace("## Unreleased\n", heading + "\n", 1)
elif args.note and args.note.strip():
    log = log[:first] + f"{heading}\n\n- {args.note.strip()}\n\n" + log[first:]
else:
    parser.error("supply a release note or add a populated ## Unreleased section")

try:
    manifest.write_text(cargo)
    for lock in locks:
        subprocess.run(["cargo", "update", "--offline", "-p", "fluxome"], cwd=lock.parent, check=True)
    changelog.write_text(log)
except BaseException:
    for path, content in original.items():
        if not path.exists() or path.read_bytes() != content:
            path.write_bytes(content)
    raise
