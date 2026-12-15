"""Unix CLI regression tests. Only the child process gets a file size limit."""
import json
import os
import resource
import signal
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

checks = unittest.TestCase()


def limit_output():
    signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
    resource.setrlimit(resource.RLIMIT_FSIZE, (32, 32))


cli = Path(sys.argv[1]).resolve()
with tempfile.TemporaryDirectory() as directory:
    root = Path(directory)
    source = root / "input.json"
    source.write_text('{"id":"test","metabolites":[{"id":"v"}],"reactions":[{"id":"x","metabolites":{"v":1}}],"genes":[]}')
    for suffix in ("json", "json.gz", "xml", "mat"):
        dest = root / f"output.{suffix}"
        subprocess.run([cli, "convert", source, dest], check=True)
        original = dest.read_bytes()
        # Include in-place conversion, where a partial write would destroy the input.
        src = dest if suffix.startswith("json") else source
        result = subprocess.run([cli, "convert", src, dest], capture_output=True, preexec_fn=limit_output)
        checks.assertTrue(result.returncode == 1 and b"File too large" in result.stderr, result)
        checks.assertEqual(dest.read_bytes(), original)
        dest.unlink()
        checks.assertEqual(list(root.iterdir()), [source])

result = subprocess.run([cli, "convert", b"bad\xff.json", "--json"], capture_output=True)
checks.assertTrue(result.returncode == 2 and json.loads(result.stdout)["error"]["kind"] == "usage")
reader, writer = os.pipe()
os.close(reader)
with os.fdopen(writer, "wb") as closed_pipe:
    result = subprocess.run([cli, "unknown", "--json"], stdout=closed_pipe, stderr=subprocess.PIPE)
    checks.assertEqual(result.returncode, 2, result)

# An existing file keeps its access mode even under a stricter creation mask.
with tempfile.TemporaryDirectory() as directory:
    path = Path(directory) / "shared.json"
    path.write_text('{"id":"test","metabolites":[],"reactions":[],"genes":[]}')
    path.chmod(0o664)
    subprocess.run([cli, "convert", path, path], check=True, umask=0o077)
    checks.assertEqual(path.stat().st_mode & 0o777, 0o664)
