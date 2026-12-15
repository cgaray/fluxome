"""Independent file checks. Install cobra==0.32.1, scipy and jsonschema."""
import json
import subprocess
import sys
import unittest
from contextlib import nullcontext
from importlib.metadata import version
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


def convert(src, dest, *options, json_output=False):
    command = [cli, "--json"] if json_output else [cli]
    result = subprocess.run([*command, "convert", src, dest, *options], capture_output=True, text=True)
    (root / f"{dest.name}.stderr.txt").write_text(result.stderr)
    (root / f"{dest.name}.stdout.txt").write_text(result.stdout)
    result.check_returncode()
    return result


def compare(path, field, actual, expected):
    record = {"file": path.name, "field": field, "expected": expected, "actual": actual}
    with (root / "comparisons.jsonl").open("a") as log:
        print(json.dumps(record, ensure_ascii=False), file=log)
    if actual != expected:
        (root / "semantic-diff.json").write_text(json.dumps([record], indent=2))
        checks.fail(str(record))


def check(path, direction="max"):
    ext = path.suffix[1:]
    if ext == "json":
        jsonschema.validate(json.loads(path.read_text()), schema)
    elif ext == "mat":
        fields = loadmat(path, simplify_cells=True)["example"]
        compare(path, "metCharges", fields["metCharges"].tolist(), [-1, 0])
    else:
        doc = libsbml.readSBML(str(path))
        doc.checkConsistency()
        errors = [doc.getError(i) for i in range(doc.getNumErrors())]
        checks.assertFalse([e for e in errors if e.getSeverity() >= libsbml.LIBSBML_SEV_ERROR], doc.getErrorLog().toString())
    model = formats[ext][1](str(path))
    compare(path, "id", model.id, "example")
    compare(path, "name", model.name, "A & B")
    compare(path, "compartments", model.compartments, {"c": "cell"})
    compare(path, "metabolites", [m.id for m in model.metabolites], ["x_c", "y_c"])
    for m, name, charge in zip(model.metabolites, ["café", "Y"], [-1, 0]):
        compare(path, f"metabolites.{m.id}.name", m.name, name)
        compare(path, f"metabolites.{m.id}.charge", m.charge, charge)
    compare(path, "reactions", [r.id for r in model.reactions], ["row-1"])
    row, = model.reactions
    compare(path, "row.name", row.name, "row")
    compare(path, "row.bounds", row.bounds, (0, 1000))
    compare(path, "row.metabolites", {m.id: v for m, v in row.metabolites.items()}, {"x_c": -2, "y_c": 1})
    compare(path, "row.objective_coefficient", row.objective_coefficient, 1)
    compare(path, "objective_direction", model.objective_direction, direction)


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

def missing_charge():
    # Keep a missing charge distinct from zero through MAT, including gzip.
    src = root / "partial.json"
    io.save_json_model(model, str(src))
    data = json.loads(src.read_text())
    del data["metabolites"][1]["charge"]
    data["metabolites"][0]["notes"] = {"source": "example"}
    data["metabolites"][0]["annotation"] = {"custom": "a", "hmdb": "b"}
    src.write_text(json.dumps(data))
    mat = root / "partial.mat.gz"
    result = convert(src, mat, json_output=True)
    checks.assertEqual(json.loads(result.stdout)["wrote"], str(mat))
    checks.assertIn("note fields: 1, unsupported annotation fields: 1", result.stderr)
    back = root / "back.json"
    convert(mat, back)
    x, y = json.loads(back.read_text())["metabolites"]
    compare(back, "metabolites.x_c.charge", x.get("charge"), -1)
    compare(back, "metabolites.y_c.charge", {"value": y["charge"]} if "charge" in y else {}, {})
    compare(back, "metabolites.x_c.notes.present", "notes" in x, False)
    compare(back, "metabolites.x_c.annotation", x["annotation"], {"hmdb": "b"})


def matrix():
    for source, (save, _) in formats.items():
        src = root / f"input.{source}"
        save(model, str(src))
        check(src)
        for target in formats:
            dest = root / f"from-{source}.{target}"
            convert(src, dest)
            check(dest)

    # A reader can load the file successfully while reversing its direction.
    src = root / "input.json"
    for target in formats:
        dest = root / f"min.{target}"
        result = convert(src, dest, "--minimize")
        if target == "json":
            checks.assertIn("may maximize", result.stderr)
            compare(dest, "objective_direction", json.loads(dest.read_text())["objective_direction"], "min")
            compare(dest, "COBRApy.objective_direction", io.load_json_model(str(dest)).objective_direction, "max")
        else:
            check(dest, "min")

    # Compare file-level metadata to what independent writers and readers see.
    model.annotation = {"pubmed": ["12345", "67890"]}
    model.notes = {"source": "archive"}
    for source, target in [("json", "xml"), ("xml", "json")]:
        src, dest = root / f"meta.{source}", root / f"converted.{target}"
        formats[source][0](model, str(src))
        convert(src, dest)
        check(dest)
        back = formats[target][1](str(dest))
        compare(dest, "notes", back.notes, model.notes)
        compare(dest, "annotation", back.annotation, model.annotation)

    # A model ID and compartment can collide with generated reaction/species IDs.
    data = json.loads((root / "meta.json").read_text())
    data["reactions"][0]["id"] = "row"
    data["id"] = "R_row"
    data["compartments"] = {"M_x_c": "cell"}
    for item in data["metabolites"]:
        item["compartment"] = "M_x_c"
    src, dest = root / "collision.json", root / "collision.xml"
    src.write_text(json.dumps(data))
    convert(src, dest)
    doc = libsbml.readSBML(str(dest))
    doc.checkConsistency()
    checks.assertEqual(doc.getNumErrors(libsbml.LIBSBML_SEV_ERROR), 0, doc.getErrorLog().toString())


case = sys.argv[3] if len(sys.argv) > 3 else "all"
with nullcontext(sys.argv[2]) if len(sys.argv) > 2 else TemporaryDirectory() as directory:
    root = Path(directory)
    (root / "environment.json").write_text(json.dumps({
        "python": sys.version, **{pkg: version(pkg) for pkg in ("cobra", "scipy", "jsonschema", "python-libsbml")}
    }, indent=2))
    missing_charge()
    if case == "all":
        matrix()
    (root / "semantic-diff.json").write_text("[]\n")
