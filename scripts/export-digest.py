"""Hash the exact bytes from all six writers for cross-platform comparison."""
import hashlib
import os
import tempfile
from pathlib import Path

import fluxome

with tempfile.TemporaryDirectory() as directory:
    root = Path(directory)
    source = root / "input.json"
    source.write_text(
        '{"id":"example","name":"A & B","compartments":{"c":"cell"},'
        '"metabolites":[{"id":"x","name":"café","charge":-1,"compartment":"c"}],'
        '"reactions":[{"id":"row-1","metabolites":{"x":-0.1},"objective_coefficient":1}]}',
        encoding="utf-8",
    )
    model = fluxome.read(source)
    digest = hashlib.sha256()
    for ext in ("json", "xml", "mat", "json.gz", "xml.gz", "mat.gz"):
        path = root / f"output.{ext}"
        model.write(path)
        digest.update(hashlib.sha256(path.read_bytes()).digest())
    print(digest.hexdigest())
    if output := os.getenv("GITHUB_OUTPUT"):
        with open(output, "a", encoding="utf-8") as stream:
            print(f"digest={digest.hexdigest()}", file=stream)
