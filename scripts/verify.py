"""Build the release CLI and preserve evidence from independent file readers."""
import argparse
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
READERS = ["cobra==0.32.1", "scipy", "jsonschema"]


def reader_command():
    if shutil.which("uv"):
        return ["uv", "run", "--no-project", "--python", "3.12", "--with", ",".join(READERS), "python"]
    env = ROOT / "target/verify-env"
    python = env / "bin/python"
    if not python.exists():
        subprocess.run([sys.executable, "-m", "venv", env], check=True)
    subprocess.run([python, "-m", "pip", "install", *READERS], check=True)
    return [python]


def verify(args, out):
    target = Path(os.getenv("CARGO_TARGET_DIR", "target")).resolve()
    cli = target / "release/fluxome"
    subprocess.run(["cargo", "build", "--release", "--locked", "-p", "fluxome-cli",
                    "--target-dir", target], check=True)

    def run_test(name, command):
        with (out / f"{name}.log").open("w") as log:
            result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
        if result.returncode:
            print((out / f"{name}.log").read_text(), file=sys.stderr)
            result.check_returncode()

    if args.case in ("all", "write-failure"):
        run_test("file-safety", [sys.executable, "-O", "scripts/test-cli-io.py", cli])
    if args.case != "write-failure":
        run_test("readers", [*reader_command(), "-O", "scripts/test-compatibility.py", cli, out, args.case])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("suite", choices=["io"])
    parser.add_argument("--case", choices=["all", "missing-charge", "write-failure"], default="all")
    args = parser.parse_args()
    os.chdir(ROOT)
    base = ROOT / "target/verify/io"
    base.mkdir(parents=True, exist_ok=True)
    out = Path(tempfile.mkdtemp(dir=base, prefix=args.case + "-"))
    print(f"Evidence: {out}", flush=True)
    status = "PASS"
    try:
        verify(args, out)
    except (OSError, subprocess.CalledProcessError) as error:
        status = "FAIL"
        print(error, file=sys.stderr)
        (out / "failure.txt").write_text(str(error))
    files = {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
             for p in sorted(out.iterdir()) if p.is_file()}
    (out / "checksums.json").write_text(json.dumps(files, indent=2) + "\n")
    comparisons = out / "comparisons.jsonl"
    count = len(comparisons.read_text().splitlines()) if comparisons.exists() else 0
    summary = {"comparisons": count, "case": args.case, "status": status, "platform": platform.platform(), "files": len(files)}
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    report = f"### CLI I/O · {args.case} · {status}\n\n"
    if count:
        report += f"{count} field comparisons. See comparisons.jsonl and checksums.json.\n"
    for path in sorted(out.glob("*.stderr.txt")):
        if path.stat().st_size:
            report += f"\n- {path.name}: {path.read_text().strip()}\n"
    for name in ("semantic-diff.json", "failure.txt") if status == "FAIL" else ():
        if (out / name).exists():
            report += f"\n```\n{(out / name).read_text()}\n```\n"
    (out / "report.md").write_text(report)
    print(report)
    if os.getenv("GITHUB_STEP_SUMMARY"):
        with open(os.environ["GITHUB_STEP_SUMMARY"], "a") as stream:
            stream.write(report)
    return int(status == "FAIL")


if __name__ == "__main__":
    sys.exit(main())
