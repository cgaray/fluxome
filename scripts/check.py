"""Run the same pre-commit and pre-push checks as CI."""
import argparse
import ast
import os
import subprocess
import sys
from pathlib import Path


def run(*command):
    print("+", *command, flush=True)
    try:
        result = subprocess.run(command)
    except FileNotFoundError:
        hint = " (install with cargo install typos-cli --locked)" if command[0] == "typos" else ""
        sys.exit(f"Missing executable: {command[0]}{hint}")
    if result.returncode:
        sys.exit(result.returncode)


def pre_commit():
    for path in sorted(Path("scripts").rglob("*.py")):
        for node in ast.walk(ast.parse(path.read_bytes(), filename=str(path))):
            if isinstance(node, ast.Assert):
                sys.exit(f"{path}:{node.lineno}: Python -O removes assert")
    run("cargo", "fmt", "--all", "--check")
    run("typos")


def pre_push():
    # Preserve local build flags while applying CI's warning policy.
    flags = os.environ.get("RUSTFLAGS", "")
    if flags != "-D warnings":
        os.environ["RUSTFLAGS"] = f"{flags} -D warnings".strip()
    run("cargo", "clippy", "--workspace", "--all-targets", "--locked")
    # The workspace build alone leaves the binding crate empty.
    run("cargo", "clippy", "-p", "fluxome-py", "--features", "python", "--all-targets", "--locked")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", nargs="?", choices=["pre-commit", "pre-push", "all"], default="all")
    stage = parser.parse_args().stage
    os.chdir(Path(__file__).resolve().parents[1])
    if stage != "pre-push":
        pre_commit()
    if stage != "pre-commit":
        pre_push()
