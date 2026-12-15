"""Independent file checks. Install cobra==0.32.1, scipy and jsonschema."""
import json
import subprocess
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import cobra
import jsonschema
import libsbml
from cobra import io
from scipy.io import loadmat

checks = unittest.TestCase()

cli = Path(sys.argv[1]).resolve()
schema = json.loads(Path(io.__file__).with_name("schema_v1.json").read_text())
formats = {
    "json": (io.save_json_model, io.load_json_model),
    "mat": (io.save_matlab_model, io.load_matlab_model),
    "xml": (io.write_sbml_model, io.read_sbml_model),
}


def check(path, direction="max"):
    ext = path.suffix[1:]
    if ext == "json":
        jsonschema.validate(json.loads(path.read_text()), schema)
    elif ext == "mat":
        fields = loadmat(path, simplify_cells=True)["example"]
        checks.assertEqual(fields["metCharges"].tolist(), [-1, 0])
    else:
        doc = libsbml.readSBML(str(path))
        doc.checkConsistency()
        errors = [doc.getError(i) for i in range(doc.getNumErrors())]
        checks.assertFalse([e for e in errors if e.getSeverity() >= libsbml.LIBSBML_SEV_ERROR], doc.getErrorLog().toString())
    model = formats[ext][1](str(path))
    checks.assertEqual((model.id, model.name), ("example", "A & B"))
    checks.assertEqual(model.compartments, {"c": "cell"})
    checks.assertEqual([(m.id, m.name, m.charge) for m in model.metabolites], [("x_c", "café", -1), ("y_c", "Y", 0)])
    row, = model.reactions
    checks.assertEqual((row.id, row.name, row.bounds), ("row-1", "row", (0, 1000)))
    checks.assertEqual({m.id: v for m, v in row.metabolites.items()}, {"x_c": -2, "y_c": 1})
    checks.assertTrue(row.objective_coefficient == 1 and model.objective_direction == direction)


model = cobra.Model("example")
model.name = "A & B"
row = cobra.Reaction("row-1", name="row")
row.add_metabolites({
    cobra.Metabolite("x_c", name="café", compartment="c", charge=-1): -2,
    cobra.Metabolite("y_c", name="Y", compartment="c", charge=0): 1,
})
model.add_reactions([row])
model.compartments = {"c": "cell"}
model.objective = row

with TemporaryDirectory() as directory:
    root = Path(directory)
    for source, (save, _) in formats.items():
        src = root / f"input.{source}"
        save(model, str(src))
        check(src)
        for target in formats:
            dest = root / f"output.{target}"
            subprocess.run([cli, "convert", src, dest], check=True)
            check(dest)

    # A reader can load the file successfully while reversing its direction.
    src = root / "input.json"
    for target in formats:
        dest = root / f"min.{target}"
        result = subprocess.run([cli, "convert", src, dest, "--minimize"], check=True, capture_output=True, text=True)
        if target == "json":
            checks.assertIn("may maximize", result.stderr)
            checks.assertEqual(json.loads(dest.read_text())["objective_direction"], "min")
            checks.assertEqual(io.load_json_model(str(dest)).objective_direction, "max")  # COBRApy 0.32.1
        else:
            check(dest, "min")

    # Keep a missing charge distinct from zero through MAT, including gzip.
    data = json.loads(src.read_text())
    del data["metabolites"][1]["charge"]
    data["metabolites"][0]["notes"] = {"source": "example"}
    data["metabolites"][0]["annotation"] = {"custom": "a", "hmdb": "b"}
    src.write_text(json.dumps(data))
    mat = root / "partial.mat.gz"
    result = subprocess.run([cli, "--json", "convert", src, mat], capture_output=True, text=True, check=True)
    checks.assertEqual(json.loads(result.stdout)["wrote"], str(mat))
    checks.assertIn("note fields: 1, unsupported annotation fields: 1", result.stderr)
    back = root / "back.json"
    subprocess.run([cli, "convert", mat, back], check=True)
    x, y = json.loads(back.read_text())["metabolites"]
    checks.assertTrue(x["charge"] == -1 and "charge" not in y)
    checks.assertTrue("notes" not in x and x["annotation"] == {"hmdb": "b"})

    # Compare file-level metadata to what independent writers and readers see.
    model.annotation = {"pubmed": ["12345", "67890"]}
    model.notes = {"source": "archive"}
    for source, target in [("json", "xml"), ("xml", "json")]:
        src, dest = root / f"meta.{source}", root / f"converted.{target}"
        formats[source][0](model, str(src))
        subprocess.run([cli, "convert", src, dest], check=True)
        check(dest)
        back = formats[target][1](str(dest))
        checks.assertEqual(back.notes, model.notes)
        checks.assertEqual(back.annotation, model.annotation)

    # A model ID and compartment can collide with generated reaction/species IDs.
    data = json.loads((root / "meta.json").read_text())
    data["reactions"][0]["id"] = "row"
    data["id"] = "R_row"
    data["compartments"] = {"M_x_c": "cell"}
    for item in data["metabolites"]:
        item["compartment"] = "M_x_c"
    src, dest = root / "collision.json", root / "collision.xml"
    src.write_text(json.dumps(data))
    subprocess.run([cli, "convert", src, dest], check=True)
    doc = libsbml.readSBML(str(dest))
    doc.checkConsistency()
    checks.assertEqual(doc.getNumErrors(libsbml.LIBSBML_SEV_ERROR), 0, doc.getErrorLog().toString())
