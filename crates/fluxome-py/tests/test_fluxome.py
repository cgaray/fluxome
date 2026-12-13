"""The Python API on e_coli_core, with the reference values of the Rust tests
(crates/fluxome/tests)."""

import copy
import errno
import math
import statistics
import threading
import time
import warnings
from pathlib import Path

import pytest

import fluxome

DATA = Path(__file__).resolve().parents[2] / "fluxome" / "tests" / "data"
GROWTH = 0.8739215069684307
ESSENTIAL = ["b0720", "b1136", "b1779", "b2415", "b2416", "b2779", "b2926"]


@pytest.fixture
def model():
    return fluxome.read(DATA / "e_coli_core.json")


def toy():
    """A -> B directly, or through C in two steps; B is exported."""
    m = fluxome.Model("toy")
    m.add_reaction("in", "-> a", bounds=(0, 10))
    m.add_reaction("direct", "a -> b")
    m.add_reaction("via1", "a -> c")
    m.add_reaction("via2", "c -> b")
    m.add_reaction("out", "b ->")
    m.objective = "out"
    return m


# ---- reading, writing, and the model's contents ----


def test_read_both_formats(model):
    sbml = fluxome.read(str(DATA / "e_coli_core.xml"))
    for m in (model, sbml):
        assert (len(m.reactions), len(m.metabolites), len(m.genes)) == (95, 72, 137)
        assert m.id == "e_coli_core"
        assert m.objective == {"BIOMASS_Ecoli_core_w_GAM": 1.0}
        assert m.objective_direction == "max"
    assert sbml.reactions.ids() == model.reactions.ids()
    assert repr(model) == "<Model e_coli_core: 95 reactions, 72 metabolites, 137 genes>"


def test_readonly_destination(tmp_path):
    path = tmp_path / "read only.json"
    path.write_bytes(b"keep me")
    original = path.stat().st_mode
    path.chmod(0o444)
    try:
        with pytest.raises(PermissionError) as exc:
            fluxome.Model().write(path)
        assert exc.value.filename == str(path)
        assert path.read_bytes() == b"keep me"
        assert list(tmp_path.iterdir()) == [path]
    finally:
        path.chmod(original)


def test_file_error_details(tmp_path):
    path = tmp_path / "broken.json.gz"
    path.write_bytes(b"invalid gzip")
    with pytest.raises(OSError) as exc:
        fluxome.read(path)
    assert exc.value.filename == str(path)
    assert exc.value.errno is None


def test_view_get_default():
    view = fluxome.Model().genes
    sentinel = object()
    assert view.get("missing") is None
    assert view.get("missing", sentinel) is sentinel


def test_missing_file_and_bad_extension(tmp_path):
    missing = tmp_path / "missing file.json"
    with pytest.raises(FileNotFoundError) as exc:
        fluxome.read(missing)
    assert exc.value.filename == str(missing)
    assert exc.value.errno == errno.ENOENT
    (tmp_path / "m.txt").write_text("")
    with pytest.raises(ValueError, match="unknown model file type"):
        fluxome.read(tmp_path / "m.txt")


@pytest.mark.parametrize("ext", ["json", "json.gz", "xml", "xml.gz", "mat", "mat.gz"])
def test_write_round_trip(model, tmp_path, ext):
    path = tmp_path / f"model.{ext}"
    model.objective_direction = "min"
    model.reactions["PGK"].bounds = (-5, 5)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        model.write(path)
    expected = {"json": "objective_direction", "mat": "MAT omits metadata"}.get(ext.split(".")[0])
    if expected:
        assert len(caught) == 1 and expected in str(caught[0].message)
    else:
        assert not caught
    back = fluxome.read(path)
    assert back.objective_direction == "min"
    assert back.reactions.ids() == model.reactions.ids()
    assert back.reactions["PGK"].bounds == (-5.0, 5.0)
    assert back.reactions["PFK"].gene_rule == model.reactions["PFK"].gene_rule
    assert math.isclose(back.fba().objective, model.fba().objective, rel_tol=1e-9)


def test_reaction_properties(model):
    r = model.reactions["PGK"]
    assert r.id == "PGK"
    assert r.name == "Phosphoglycerate kinase"
    assert r.bounds == (-1000.0, 1000.0)
    assert r.gene_rule == r.gene_reaction_rule == "b2926"
    assert r.equation == "3pg_c + atp_c <=> 13dpg_c + adp_c"
    assert r.metabolites == {"3pg_c": -1.0, "atp_c": -1.0, "13dpg_c": 1.0, "adp_c": 1.0}
    assert r.subsystem == "Glycolysis/Gluconeogenesis"
    assert [g.id for g in r.genes] == ["b2926"]
    assert r.reversibility and not r.boundary
    assert model.reactions["EX_glc__D_e"].boundary
    assert repr(r) == "<Reaction PGK: 3pg_c + atp_c <=> 13dpg_c + adp_c>"
    assert model.reactions[0].id == model.reactions.ids()[0]
    assert model.reactions[-1].id == model.reactions.ids()[-1]
    assert model.reactions.get_by_id("PGK") == r
    assert "PGK" in model.reactions and "pgk" not in model.reactions
    assert model.reactions.get("nope") is None
    assert [x.id for x in model.reactions][:3] == model.reactions.ids()[:3]
    assert len({r, model.reactions["PGK"]}) == 1


def test_handles_write_through(model):
    glc = model.reactions["EX_glc__D_e"]
    glc.lower_bound = -5
    assert model.reactions["EX_glc__D_e"].bounds == (-5.0, 1000.0)
    assert math.isclose(model.fba()["EX_glc__D_e"], -5.0, abs_tol=1e-9)
    glc.bounds = (-10, 0)
    assert glc.upper_bound == 0.0
    with pytest.raises(ValueError):
        glc.lower_bound = 1  # above the upper bound
    with pytest.raises(ValueError):
        glc.bounds = (math.nan, 0)
    assert glc.bounds == (-10.0, 0.0)
    pfk = model.reactions["PFK"]
    pfk.gene_rule = "b3916 or new_gene"
    assert "new_gene" in model.genes
    with pytest.raises(ValueError, match="gene rule"):
        pfk.gene_rule = "b3916 and (b1723"
    pfk.knock_out()
    assert pfk.bounds == (0.0, 0.0)


def test_annotation_and_notes(model, tmp_path):
    # as cobrapy shows them: annotation values are lists, but for one SBO term
    pgk = model.reactions["PGK"]
    assert pgk.annotation["ec-code"] == ["2.7.2.3"] and pgk.annotation["sbo"] == "SBO:0000176"
    assert pgk.notes == {"original_bigg_ids": ["PGK"]}
    assert model.metabolites["atp_c"].notes["original_bigg_ids"] == ["atp_c"]
    assert model.genes["b2926"].annotation
    # the dicts are copies; assigning one changes the model
    pgk.notes["x"] = "lost"
    assert "x" not in pgk.notes
    pgk.notes = {"source": "manual", "ids": ["a", "b"]}
    pgk.annotation = {"kegg.reaction": "R01512", "rhea": ["1", "2"]}
    model.genes["b2926"].notes = {"essential": "yes"}
    path = tmp_path / "m.json"
    model.write(path)
    back = fluxome.read(path)
    assert back.reactions["PGK"].notes == {"source": "manual", "ids": ["a", "b"]}
    assert back.reactions["PGK"].annotation == {"kegg.reaction": ["R01512"], "rhea": ["1", "2"]}
    assert back.genes["b2926"].notes == {"essential": "yes"}
    with pytest.raises(TypeError):
        pgk.notes = {"n": 1}
    # undone by a context, like other changes
    with model:
        pgk.notes = {}
    assert pgk.notes["source"] == "manual"


def test_metabolites_and_genes(model):
    atp = model.metabolites["atp_c"]
    assert (atp.compartment, atp.formula, atp.charge) == ("c", "C10H12N5O13P3", -4)
    assert "PGK" in [r.id for r in atp.reactions]
    atp.charge = -3
    assert model.metabolites["atp_c"].charge == -3
    g = model.genes["b2926"]
    assert g.name == "pgk"
    assert [r.id for r in g.reactions] == ["PGK"]


def test_unknown_ids_suggest_the_closest(model):
    with pytest.raises(KeyError, match=r'no reaction "pgk" \(did you mean "PGK"\?\)'):
        model.reactions["pgk"]
    sol = model.fba()
    with pytest.raises(KeyError, match='did you mean "EX_glc__D_e"'):
        sol["EX_glc_D_e"]
    with pytest.raises(KeyError, match="no gene"):
        model.deletions(genes=["b9999"])
    with pytest.raises(KeyError):
        model.fva(["nope"])
    with pytest.raises(IndexError):
        model.reactions[95]


def test_add_reaction():
    m = fluxome.Model("t")
    r = m.add_reaction("PGK", "3pg_c + atp_c <=> 13dpg_c + adp_c", bounds=(-1000, 1000), rule="b2926")
    assert r.equation == "3pg_c + atp_c <=> 13dpg_c + adp_c"
    assert r.gene_rule == "b2926" and "b2926" in m.genes
    assert len(m.metabolites) == 4
    a = m.add_reaction("ATPM", "atp_c -> adp_c", bounds=(8.39, 1000), name="maintenance", subsystem="x")
    assert (a.lower_bound, a.name, a.subsystem) == (8.39, "maintenance", "x")
    assert m.add_reaction("back", "a <- b").bounds == (-1000.0, 0.0)
    # bad arguments add nothing
    assert m.validate() is None
    with pytest.raises(ValueError, match="coefficient"):
        m.add_reaction("overflow", "1e308 fresh[new] + 1e308 fresh_new -> a")
    assert "fresh_new" not in m.metabolites and "overflow" not in m.reactions
    assert m.validate() is None
    n = len(m.reactions)
    with pytest.raises(ValueError, match="already has"):
        m.add_reaction("PGK", "a -> b")
    with pytest.raises(ValueError, match="equation"):
        m.add_reaction("bad", "a + b")
    with pytest.raises(ValueError):
        m.add_reaction("bad", "x -> y", bounds=(1, 0))
    with pytest.raises(ValueError, match="gene rule"):
        m.add_reaction("bad", "x -> y", rule="g1 and")
    assert len(m.reactions) == n and "x" not in m.metabolites


def test_fba_after_replacing_a_reaction_reports_the_new_id():
    # the cached LP must not outlive a change of ids with the same shape (#4)
    m = fluxome.Model("toy")
    m.add_reaction("in", "-> a", bounds=(0, 10))
    m.add_reaction("out", "a ->", bounds=(0, 1000))
    m.objective = "out"
    assert m.fba()["out"] == pytest.approx(10)
    m.remove_reactions(["out"])
    m.add_reaction("secrete", "a ->", bounds=(0, 1000))
    m.objective = "secrete"
    s = m.fba()
    assert set(s.fluxes) == {"in", "secrete"}
    assert s["secrete"] == pytest.approx(10)


def test_objective_coefficients_must_be_finite(model):
    # a NaN or infinite coefficient is refused, not a panic at solve time (#6)
    n = len(model.reactions)
    for bad in (math.nan, math.inf):
        with pytest.raises(ValueError, match="objective coefficient"):
            model.reactions["PGK"].objective_coefficient = bad
        with pytest.raises(ValueError, match="objective coefficient"):
            model.objective = {"PGK": bad}
        with pytest.raises(ValueError, match="objective coefficient"):
            model.add_reaction("new", "a -> b", objective=bad)
    assert len(model.reactions) == n
    assert model.fba().objective == pytest.approx(0.873922, abs=1e-6)


def test_objective(model):
    model.objective = "ATPM"
    assert model.objective == {"ATPM": 1.0}
    assert model.fba().objective > 100
    model.objective = {"BIOMASS_Ecoli_core_w_GAM": 2.0}
    assert math.isclose(model.fba().objective, 2 * GROWTH, rel_tol=1e-7)
    model.objective = model.reactions["BIOMASS_Ecoli_core_w_GAM"]
    model.objective_direction = "min"
    assert model.fba().objective == pytest.approx(0.0, abs=1e-9)
    with pytest.raises(KeyError):
        model.objective = "nope"
    with pytest.raises(ValueError):
        model.objective_direction = "sideways"


def test_conversion_can_read_the_model():
    model = fluxome.Model()
    view = model.genes

    class Value:
        def __float__(self):
            assert len(view) == 0
            raise ValueError("conversion stopped")

    with pytest.raises(ValueError, match="conversion stopped"):
        model.objective = {"unused": Value()}
    assert model.objective == {}


def test_conversion_can_change_its_source_dictionary():
    model = fluxome.Model()

    class Value:
        def __float__(self):
            values.clear()
            return 1.0

    values = {"missing": Value()}
    with pytest.raises(KeyError, match="missing"):
        model.objective = values
    assert not values
    assert model.objective == {}


def test_nested_copy_isolation(model):
    item = model.genes[0]
    original = item.name
    with model:
        item.name = "outer"
        with pytest.raises(ValueError, match="cancel"):
            with model:
                item.name = "inner"
                snapshot = model.copy()
                raise ValueError("cancel")
        assert item.name == "outer"
    assert item.name == original
    assert snapshot.genes[0].name == "inner"
    snapshot.genes[0].name = "independent"
    assert item.name == original


def test_context_manager_and_copies(model):
    with model:
        model.reactions["PGI"].knock_out()
        model.add_reaction("extra", "a -> b")
        assert "extra" in model.reactions
    assert model.reactions["PGI"].bounds == (-1000.0, 1000.0)
    assert "extra" not in model.reactions
    c = model.copy()
    c.reactions["PGI"].knock_out()
    assert model.reactions["PGI"].bounds == (-1000.0, 1000.0)
    assert copy.deepcopy(model).reactions["PGI"].bounds == (-1000.0, 1000.0)


# ---- analyses ----


def test_fba(model):
    sol = model.fba()
    assert math.isclose(sol.objective, GROWTH, rel_tol=1e-7)
    assert sol.status == "optimal"
    assert math.isclose(sol["EX_glc__D_e"], -10.0, abs_tol=1e-9)
    assert sol[model.reactions.ids().index("EX_glc__D_e")] == sol["EX_glc__D_e"]
    assert sol[model.reactions["EX_glc__D_e"]] == sol["EX_glc__D_e"]
    fluxes = sol.fluxes
    assert isinstance(fluxes, dict) and len(fluxes) == len(sol) == 95
    assert list(fluxes) == model.reactions.ids() == list(sol)
    assert dict(sol) == fluxes
    assert set(sol.shadow_prices) == set(model.metabolites.ids())
    assert "PGK" in sol.reduced_costs
    # optimize() re-solves the cached LP warm: equal up to rounding
    assert math.isclose(model.optimize().objective, sol.objective, rel_tol=1e-12)


def test_infeasible_and_unbounded():
    m = toy()
    m.reactions["out"].lower_bound = 20
    with pytest.raises(fluxome.Infeasible):
        m.fba()
    with pytest.raises(fluxome.SolverError):
        m.fba()
    m = toy()
    for r in m.reactions:
        r.upper_bound = math.inf
    with pytest.raises(fluxome.Unbounded):
        m.fba()
    assert m.fva(["out"], fraction=0.0)["out"] == (0.0, math.inf)
    assert issubclass(fluxome.Infeasible, fluxome.SolverError)
    assert issubclass(fluxome.Unbounded, fluxome.SolverError)


def test_pfba(model):
    p = model.pfba()
    assert math.isclose(p.objective, GROWTH, rel_tol=1e-7)
    assert math.isclose(p.total_flux, 518.4220855, rel_tol=1e-6)
    relaxed = model.pfba(fraction=0.5)
    assert relaxed.total_flux < p.total_flux
    assert math.isclose(relaxed.objective, 0.5 * GROWTH, rel_tol=1e-6)
    with pytest.raises(ValueError):
        model.pfba(fraction=1.5)


def test_fva(model):
    r = model.fva()
    assert len(r) == 95 and math.isclose(r.optimum, GROWTH, rel_tol=1e-9)
    lo, hi = r["BIOMASS_Ecoli_core_w_GAM"]
    assert math.isclose(lo, GROWTH, rel_tol=1e-6) and math.isclose(hi, GROWTH, rel_tol=1e-6)
    assert r["EX_glc__D_e"] == pytest.approx((-10.0, -10.0), abs=1e-6)
    p = model.pfba()
    for rid, (lo, hi) in r.items():
        assert lo - 1e-6 <= p[rid] <= hi + 1e-6, rid
    assert r.to_dict() == dict(r.items())

    r0 = model.fva(["BIOMASS_Ecoli_core_w_GAM", "PGI"], fraction=0.0)
    assert len(r0) == 2 and list(r0) == ["BIOMASS_Ecoli_core_w_GAM", "PGI"]
    lo, hi = r0["BIOMASS_Ecoli_core_w_GAM"]
    assert math.isclose(hi, GROWTH, rel_tol=1e-6) and abs(lo) < 1e-9
    assert "PFK" not in r0 and r0.get("PFK") is None
    with pytest.raises(KeyError, match="analyzed"):
        r0["PFK"]
    with pytest.raises(ValueError):
        model.fva(fraction=-0.1)
    assert model.fva("PGI")["PGI"] == pytest.approx(r["PGI"], abs=1e-9)


def test_toy_network():
    m = toy()
    assert m.fba().objective == 10.0
    assert m.pfba().total_flux == pytest.approx(30.0, abs=1e-7)
    r = m.fva()
    assert r["direct"] == pytest.approx((0.0, 10.0), abs=1e-7)
    assert r["via1"][1] == pytest.approx(10.0, abs=1e-7)
    assert m.fva(fraction=0.5)["out"] == pytest.approx((5.0, 10.0), abs=1e-7)
    d = m.deletions(reactions=["direct"])
    assert d["direct"].objective == pytest.approx(10.0, abs=1e-7)
    d = m.deletions(reactions=["direct", "via1"], pairs=True)
    assert abs(d["direct", "via1"].objective) < 1e-7


def test_gene_deletions(model):
    genes = model.deletions()
    assert len(genes) == 137
    assert math.isclose(genes.wild_type, GROWTH, rel_tol=1e-9)
    assert abs(genes["b1779"].objective) < 1e-6
    assert 0.8 < genes["b4025"].objective < GROWTH
    assert math.isclose(genes["b0875"].objective, GROWTH, rel_tol=1e-6)
    assert sorted(d.id for d in genes.lethal()) == ESSENTIAL
    assert sorted(d.id for d in genes.lethal(threshold=0.01)) == ESSENTIAL
    assert genes["b1779"].is_lethal() and not genes["b4025"].is_lethal()
    assert genes["b1779"].ids == ("b1779",)
    d = genes.to_dict()
    assert len(d) == 137 and d["b4025"] == genes["b4025"].objective
    assert len(list(genes)) == 137


def test_reaction_and_pair_deletions(model):
    rxns = model.deletions(reactions=["BIOMASS_Ecoli_core_w_GAM", "ATPM"])
    assert rxns["BIOMASS_Ecoli_core_w_GAM"].is_lethal(0.01)
    assert rxns["ATPM"].relative > 1.0
    assert len(model.deletions(reactions=True)) == 95
    both = model.deletions(genes=["b3916", "b1723", "b4025"], pairs=True)
    assert len(both) == 3
    assert [d.id for d in both][0] == "b3916+b1723"
    assert both["b3916+b1723"].ids == ("b3916", "b1723")
    assert both[("b1723", "b3916")].id == "b3916+b1723"
    with pytest.raises(ValueError, match="not both"):
        model.deletions(genes=["b4025"], reactions=True)
    with pytest.raises(ValueError, match="method"):
        model.deletions(method="magic")


def test_moma_and_room(model):
    wt = model.pfba()
    for gene, growth, dist in [
        ("b4025", 0.8425697466822636, 70.96499763492464),
        ("b0767", 0.8321671165963798, 71.06716241335685),
    ]:
        sol = model.without_genes([gene]).moma(wt)
        assert sol.objective == pytest.approx(growth, abs=1e-6)
        assert sum(abs(sol[r] - wt[r]) for r in wt) == pytest.approx(dist, abs=1e-5)
    mutant = model.without_genes("b4025")
    assert mutant.reactions["PGI"].bounds == (0.0, 0.0)
    assert model.reactions["PGI"].bounds == (-1000.0, 1000.0)
    assert mutant.room(wt).objective > 0.8
    relaxed = mutant.room(wt, linear=True)
    assert 0 < relaxed.objective <= GROWTH
    assert model.without_reactions(["PGI"]).reactions["PGI"].bounds == (0.0, 0.0)

    scan = model.deletions(genes=["b4025", "b0767", "b2914"], method="moma")
    assert scan["b4025"].objective == pytest.approx(0.8425697466822636, abs=1e-6)
    assert scan["b2914"].objective == pytest.approx(scan.wild_type, abs=1e-9)
    # ROOM scans solve a MILP per deletion: a small one here
    room = toy().deletions(reactions=["direct", "via1"], method="room")
    assert 9 < room["direct"].objective <= 10 + 1e-6


def test_undefined_sample_statistics(model):
    empty = model.sample(0)
    assert math.isnan(empty.mean("PGK"))
    assert math.isnan(empty.std("PGK"))
    assert math.isnan(empty.quantile("PGK", 0.5))
    assert math.isnan(model.sample(1).std("PGK"))


def test_sampling(model):
    s = model.sample(100, thinning=20)
    assert s.shape == (100, 95) and len(s) == 100
    assert s.reaction_ids == model.reactions.ids()
    pgk = s["PGK"]
    assert len(pgk) == 100
    assert s.mean("PGK") == pytest.approx(statistics.mean(pgk), rel=1e-12, abs=1e-12)
    assert s.std("PGK") == pytest.approx(statistics.stdev(pgk), rel=1e-12)
    assert s.quantile("PGK", 0.5) == pytest.approx(statistics.median(pgk), rel=1e-12)
    assert s.quantile("PGK", 0.0) == min(pgk) and s.quantile("PGK", 1.0) == max(pgk)
    assert s.std("PGI") > 0.1
    assert all(v >= 8.39 - 1e-6 for v in s["ATPM"])
    with pytest.raises(KeyError, match='did you mean "PGK"'):
        s["pgk"]
    with pytest.raises(ValueError):
        s.quantile("PGK", 1.5)
    rows = s.tolist()
    assert len(rows) == 100 and rows[3][model.reactions.ids().index("PGK")] == pgk[3]
    # the same seed gives the same samples
    assert model.sample(20, thinning=10, seed=7).tolist() == model.sample(20, thinning=10, seed=7).tolist()
    assert model.sample(20, thinning=10, seed=7).tolist() != model.sample(20, thinning=10, seed=8).tolist()
    near = model.sample(50, thinning=10, fraction=0.9)
    assert min(near["BIOMASS_Ecoli_core_w_GAM"]) >= 0.9 * GROWTH - 1e-6
    with pytest.raises(ValueError):
        model.sample(10, thinning=0)


def test_check(model):
    report = model.check()
    for check in ["mass_balance", "charge_balance", "stoichiometric_consistency", "energy_cycles", "growth", "formulas"]:
        assert report[check].verdict == "pass", report[check].summary
    assert report["biomass_weight"].verdict == "fail"
    blocked = report["biomass_precursors"].items
    assert "atp_c" in blocked and "nad_c" in blocked
    assert len(report["blocked_reactions"].items) == 8
    assert report["duplicates"].items == ["SUCDi = FRD7"]
    assert 0.85 < report.score < 0.95
    assert "mass_balance" in report and len(list(report)) == len(report.findings)
    assert "Mass balance" in str(report)
    quick = model.check(flux=False)
    assert "energy_cycles" not in quick and "mass_balance" in quick
    with pytest.raises(KeyError):
        quick["energy_cycles"]


def test_remove_loops_and_summary(model):
    # FRD7 and SUCDi form a cycle: run it as fast as the optimum allows
    looped_model = model.copy()
    looped_model.reactions["BIOMASS_Ecoli_core_w_GAM"].bounds = (GROWTH * (1 - 1e-9), GROWTH)
    looped_model.objective = "FRD7"
    looped = looped_model.fba()
    assert looped["FRD7"] > 900
    clean = model.remove_loops(looped)
    assert abs(clean["FRD7"]) < 1e-6
    assert clean.total_flux < looped.total_flux - 1000
    assert clean["EX_glc__D_e"] == pytest.approx(looped["EX_glc__D_e"], abs=1e-6)

    s = model.summary(model.pfba())
    assert [e.metabolite for e in s.uptake] == ["o2_e", "glc__D_e", "nh4_e", "pi_e"]
    glc = s.uptake[1]
    assert (glc.reaction, glc.rate, glc.carbons, glc.carbon_share) == ("EX_glc__D_e", 10.0, 6.0, 1.0)
    assert [e.metabolite for e in s.secretion] == ["h2o_e", "co2_e", "h_e"]
    assert "glc__D_e" in str(s)
    assert [e.metabolite for e in model.summary().uptake] == ["o2_e", "glc__D_e", "nh4_e", "pi_e"]


def test_solvers(model):
    assert "feasible" in fluxome.solvers()
    assert fluxome.default_solver() == "feasible"
    assert model.fba(solver="feasible").objective == pytest.approx(GROWTH, rel=1e-7)
    with pytest.raises(fluxome.SolverError, match="unknown solver"):
        model.fba(solver="cplex")
    if "highs" not in fluxome.solvers():
        with pytest.raises(fluxome.SolverError, match="isn't in this build"):
            model.fba(solver="highs")
    else:
        assert model.fba(solver="highs").objective == pytest.approx(GROWTH, rel=1e-7)


# ---- threads ----


def test_solves_release_the_gil(model):
    """A long solve on another thread doesn't stop this one."""
    gaps = []
    duration = []

    def work():
        start = time.perf_counter()
        model.sample(20000, thinning=500)
        duration.append(time.perf_counter() - start)

    t = threading.Thread(target=work)
    t.start()
    last = time.perf_counter()
    while t.is_alive():
        now = time.perf_counter()
        gaps.append(now - last)
        last = now
    t.join()
    if duration[0] < 0.1:
        pytest.skip(f"the solve was too short to tell ({duration[0]:.3f} s)")
    # holding the GIL would stall this loop for the whole solve
    assert max(gaps) < 0.5 * duration[0]


def test_threads_share_a_model(model):
    from concurrent.futures import ThreadPoolExecutor

    with ThreadPoolExecutor(4) as pool:
        results = list(pool.map(lambda _: model.fba().objective, range(8)))
    assert all(math.isclose(z, GROWTH, rel_tol=1e-7) for z in results)


def test_editing_during_a_solve_raises_runtime_error(model):
    # a running analysis keeps the model borrowed: a change made through a
    # handle is a RuntimeError, never a PanicException (#7)
    done = threading.Event()

    def work():
        while not done.is_set():
            model.fva()

    t = threading.Thread(target=work)
    t.start()
    errors, deadline = [], time.perf_counter() + 2
    try:
        while time.perf_counter() < deadline and len(errors) < 20:
            for change in (
                lambda: setattr(model.reactions["PGK"], "lower_bound", -5),
                lambda: setattr(model.metabolites["atp_c"], "name", "ATP"),
                lambda: setattr(model.genes["b0001"] if "b0001" in model.genes else model.genes[0], "name", "x"),
            ):
                try:
                    change()
                except RuntimeError as e:
                    errors.append(e)
    finally:
        done.set()
        t.join()
    if not errors:
        pytest.skip("no change landed during a solve")
    assert all("in use by another thread" in str(e) for e in errors)


# ---- numpy and pandas (optional) ----


def test_numpy(model):
    np = pytest.importorskip("numpy")
    s = model.sample(30, thinning=10)
    a = s.to_numpy()
    assert a.shape == (30, 95) and a.dtype == np.float64
    assert np.array_equal(np.asarray(s), a)
    assert np.asarray(s, dtype=np.float32).dtype == np.float32
    assert list(a[:, s.reaction_ids.index("PGK")]) == s["PGK"]


def test_pandas(model):
    pd = pytest.importorskip("pandas")
    fluxes = model.fba().to_pandas()
    assert isinstance(fluxes, pd.Series) and fluxes["EX_glc__D_e"] == pytest.approx(-10.0)
    fva = model.fva(["PGI", "PFK"]).to_pandas()
    assert list(fva.columns) == ["minimum", "maximum"] and list(fva.index) == ["PGI", "PFK"]
    dels = model.deletions().to_pandas()
    assert len(dels) == 137 and sorted(dels.index[~(dels.relative >= 0.01)]) == ESSENTIAL
    assert set(dels.columns) == {"ids", "objective", "relative", "status"}
    samples = model.sample(10, thinning=10).to_pandas()
    assert samples.shape == (10, 95) and "PGK" in samples.columns


def test_without_numpy_and_pandas(model, monkeypatch):
    import sys

    monkeypatch.setitem(sys.modules, "numpy", None)
    monkeypatch.setitem(sys.modules, "pandas", None)
    s = model.sample(5, thinning=10)
    assert len(s.tolist()) == 5
    with pytest.raises(ImportError):
        s.to_numpy()
    with pytest.raises(ImportError):
        model.fba().to_pandas()


def test_repeated_fba_follows_changes(model):
    # the LP is cached between fba() calls; bound, objective and structure
    # changes must all reach it
    base = model.fba().objective
    model.reactions["EX_glc__D_e"].lower_bound = -5.0
    lower = model.fba().objective
    assert lower < base
    model.reactions["EX_glc__D_e"].lower_bound = -10.0
    assert math.isclose(model.fba().objective, base, rel_tol=1e-9)
    model.objective = "ATPM"
    assert math.isclose(model.fba()["ATPM"], model.fba().objective)
    model.objective = "BIOMASS_Ecoli_core_w_GAM"
    model.add_reaction("FREE_ATP", "adp_c + pi_c + h_c -> atp_c + h2o_c")
    assert model.fba().objective > base


# ---- reading and writing MAT files ----


def test_mat_files(model, tmp_path):
    mat = fluxome.read(DATA / "e_coli_core.mat")
    assert len(mat.reactions) == 95 and len(mat.metabolites) == 72
    assert math.isclose(mat.fba().objective, GROWTH, rel_tol=1e-7)
    path = tmp_path / "model.mat"
    model.reactions["PGK"].bounds = (-5, 5)
    with pytest.warns(UserWarning, match="MAT omits metadata"):
        model.write(path)
    back = fluxome.read(path)
    assert back.reactions.ids() == model.reactions.ids()
    assert back.reactions["PGK"].bounds == (-5.0, 5.0)
    assert math.isclose(back.fba().objective, model.fba().objective, rel_tol=1e-9)


# ---- editing ----


def test_remove_reactions_and_exchanges(model):
    exchanges = model.exchanges
    assert len(exchanges) == 20 and "EX_glc__D_e" in exchanges and "PGK" not in exchanges
    pyk = model.reactions["PYK"]
    with model:
        model.remove_reactions(["ENO", model.reactions["PGM"]])
        assert len(model.reactions) == 93 and "ENO" not in model.reactions
        assert pyk.id == "PYK" and pyk.equation == model.reactions["PYK"].equation  # handles follow the shift
        assert model.fba().objective < 0.1
        with pytest.raises(KeyError, match="ENO"):
            model.remove_reactions("ENO")
    assert len(model.reactions) == 95 and "ENO" in model.reactions
    assert math.isclose(model.fba().objective, GROWTH, rel_tol=1e-7)
    model.remove_reactions("EX_glc__D_e")
    assert "EX_glc__D_e" not in model.exchanges


# ---- gene expression ----


def close(a, b):
    """Equal up to the solver's tolerance, as in the Rust tests."""
    return math.isclose(a, b, rel_tol=1e-6, abs_tol=1e-6)


def two_routes():
    """Two routes from A to P, each of two steps with capacity 10."""
    m = fluxome.Model("two_routes")
    m.add_reaction("uptake", "-> A")
    m.add_reaction("a1", "A -> B", bounds=(0, 10), rule="g1")
    m.add_reaction("a2", "B -> P", bounds=(0, 10), rule="g2")
    m.add_reaction("b1", "A -> C", bounds=(0, 10), rule="g3")
    m.add_reaction("b2", "C -> P", bounds=(0, 10), rule="g4 and g5")
    m.add_reaction("export", "P ->")
    m.objective = "export"
    return m


def routes(a, b):
    return {"g1": a, "g2": a, "g3": b, "g4": b, "g5": 2 * b}


def synthetic(m):
    """The Rust tests' deterministic expression for every gene, in [1, 100]."""
    return {g.id: 1.0 + (i * 7919 + 13) % 100 for i, g in enumerate(m.genes)}


def test_expression():
    m = two_routes()
    e = fluxome.Expression({"g1": 4.0, "g4": 2.0, "g5": 3, "nope": 1.0, "g2": None, "g3": float("nan")})
    assert len(e) == 4 and e["g1"] == 4.0 and e.get("g2") is None and "g3" not in e
    assert list(e) == ["g1", "g4", "g5", "nope"]
    assert e.coverage(m) == {"matched": 3, "unknown": ["nope"], "missing": ["g2", "g3"]}
    assert e.reaction_values(m) == {"a1": 4.0, "b2": 2.0}
    assert e.reaction_values(m, and_="max")["b2"] == 3.0
    assert len(fluxome.Expression([("g1", 1.0), ("g2", 2.0)])) == 2
    f = fluxome.Expression.read(DATA / "eflux_toy_control.tsv")
    assert len(f) == 5 and f["g4"] == 80.0
    with pytest.raises(FileNotFoundError):
        fluxome.Expression.read(DATA / "nope.tsv")
    with pytest.raises(ValueError, match="infinite"):
        fluxome.Expression({"g1": float("inf")})
    with pytest.raises(TypeError):
        fluxome.Expression(3)


def test_expression_from_pandas():
    pd = pytest.importorskip("pandas")
    s = pd.Series({"g1": 100.0, "g2": 100.0, "g3": 20.0, "g4": 20.0, "g5": float("nan")})
    e = fluxome.Expression(s)
    assert len(e) == 4
    assert e.to_pandas().to_dict() == e.to_dict()
    # a Series works directly too: b2 = min(g4, g5) = g4 without g5's data
    assert close(two_routes().eflux(s).objective, 12.0)


def test_eflux():
    m = two_routes()
    # route a at 100 keeps its capacity, route b at 20 gets a fifth: 10 + 2
    sol = m.eflux(fluxome.Expression(routes(100, 20)))
    assert close(sol.objective, 12.0) and close(sol["b2"], 2.0)
    sol = m.eflux(routes(20, 100), pfba=True)
    assert close(sol.objective, 12.0) and close(sol["a1"], 2.0)
    # a normalizer below the maximum caps scales at 1: route b at 20/40
    assert close(m.eflux(routes(100, 20), normalize=40).objective, 15.0)
    assert close(m.eflux(routes(100, 20), normalize="p0").objective, 20.0)
    with pytest.raises(ValueError, match="non-negative"):
        m.eflux({"g1": -1.0})
    with pytest.raises(ValueError, match="normalize"):
        m.eflux(routes(1, 1), normalize="mean")
    with pytest.raises(ValueError, match="and_"):
        m.eflux(routes(1, 1), and_="prod")
    # eflux-rs's toy example: 800 for the control, 200 for drug A
    toy = fluxome.read(DATA / "eflux_toy.json")
    c = toy.eflux(fluxome.Expression.read(DATA / "eflux_toy_control.tsv")).objective
    d = toy.eflux(fluxome.Expression.read(DATA / "eflux_toy_drugA.tsv")).objective
    assert close(c, 800.0) and close(d, 200.0)


def test_eflux_on_e_coli_core(model):
    e = synthetic(model)
    sol = model.eflux(e)
    assert 0 < sol.objective <= GROWTH + 1e-9
    p = model.eflux(e, pfba=True, solver="feasible")
    assert close(p.objective, sol.objective)
    assert p.total_flux <= sol.total_flux + 1e-6
    # uniform data with or = max scales nothing: plain FBA
    flat = model.eflux({g: 1.0 for g in model.genes.ids()}, or_="max")
    assert close(flat.objective, GROWTH)


def test_gimme():
    m = two_routes()
    r = m.gimme(routes(100, 10), threshold=50, fraction=0.5)
    assert close(r.inconsistency, 0.0) and r.used_below == {}
    assert close(r["a2"], 10.0) and close(r.solution["b1"], 0.0)
    # the full optimum needs route b: 10 flux through two reactions 40 below
    r = m.gimme(routes(100, 10), threshold=50, fraction=1.0)
    assert close(r.solution.objective, 20.0) and close(r.objective, 20.0)
    assert close(r.inconsistency, 800.0) and r.threshold == 50.0
    assert sorted(r.used_below) == ["b1", "b2"]


def test_gimme_on_e_coli_core(model):
    e = fluxome.Expression(synthetic(model))
    r = model.gimme(e, threshold=0.0, fraction=1.0)
    assert close(r.solution.objective, GROWTH) and r.inconsistency == 0.0
    r9 = model.gimme(e)
    assert r9.threshold > 1.0 and r9.inconsistency > 0.0
    assert r9.solution.objective >= 0.9 * GROWTH - 1e-6
    r1 = model.gimme(e, threshold=r9.threshold, fraction=1.0)
    assert r1.inconsistency >= r9.inconsistency - 1e-6
    # the score is what it says
    values = e.reaction_values(model)
    score = sum((r9.threshold - x) * abs(r9[j]) for j, x in values.items() if x < r9.threshold)
    assert close(score, r9.inconsistency)


def test_imat():
    m = two_routes()
    r = m.imat(routes(100, 10), low=20, high=50, epsilon=1.0)
    assert r.high == ["a1", "a2"] and r.low == ["b1", "b2"]
    assert r.active == ["a1", "a2"] and r.inactive == ["b1", "b2"]
    assert r.score == 4 and r.thresholds == (20.0, 50.0)
    assert r["a1"] >= 1.0 - 1e-6 and abs(r.solution["b1"]) < 1e-9
    r = m.imat(routes(10, 100), low=20, high=50)
    assert r.active == ["b1", "b2"]
    # a route can't be both on and off: one call is lost
    e = {"g1": 10, "g2": 10, "g3": 100, "g4": 1, "g5": 1}
    assert m.imat(e, low=20, high=50).score == 3
    with pytest.raises(ValueError):
        m.imat(e, low=50, high=20)


def test_imat_on_e_coli_core(model):
    r = model.imat(synthetic(model), epsilon=1.0)
    assert r.high and r.low
    for rid in r.high:
        assert (rid in r.active) == (abs(r[rid]) >= 1.0 - 1e-6)
    for rid in r.low:
        assert (rid in r.inactive) == (abs(r[rid]) <= 1e-6)
    assert r.score == len(r.active) + len(r.inactive) > max(len(r.high), len(r.low))


# ---- envelopes, media, gap-filling and dynamic FBA ----


def test_envelope(model):
    # cobrapy's production_envelope(model, [biomass], objective="EX_ac_e", points=5)
    env = model.envelope("EX_ac_e", points=5)
    assert env.target == "EX_ac_e" and env.x == ["BIOMASS_Ecoli_core_w_GAM"]
    assert env.carbon_sources == ["EX_glc__D_e"]
    x = [0.0, 0.2184803767, 0.4369607535, 0.6554411302, 0.8739215070]
    top = [20.0, 16.6794259941, 13.3588519882, 9.1917253638, 0.0]
    carbon = [0.6666666667, 0.55598086647, 0.44529506627, 0.30639084546, 0.0]
    assert len(env) == 5
    for p, xk, mk, ck in zip(env, x, top, carbon):
        assert p.x[0] == pytest.approx(xk, abs=1e-8)
        assert p.min == 0.0 and p.max == pytest.approx(mk, abs=1e-6)
        assert p.carbon_yield_min == 0.0 and p.carbon_yield_max == pytest.approx(ck, abs=1e-7)
    assert env[-1].x == env[4].x and len(env.axis("BIOMASS_Ecoli_core_w_GAM")) == 5
    with pytest.raises(ValueError):
        env.axis("EX_ac_e")
    with pytest.raises(IndexError):
        env[5]
    # against glucose uptake
    g = model.envelope(model.reactions["EX_ac_e"], x=["EX_glc__D_e"], points=5)
    assert [p.x[0] for p in g] == pytest.approx([-10.0, -7.6198571429, -5.2397142857, -2.8595714286, -0.4794285714])
    assert [p.max for p in g] == pytest.approx([20.0, 15.2397142857, 10.4794285714, 5.7191428571, 0.0], abs=1e-6)
    # two axes: the grid of all combinations
    assert len(model.envelope("EX_ac_e", x=["EX_glc__D_e", "EX_o2_e"], points=3)) == 9
    with pytest.raises(KeyError):
        model.envelope("EX_nope")


def test_envelope_pandas(model):
    pd = pytest.importorskip("pandas")
    df = model.envelope("EX_ac_e", x=["EX_glc__D_e", "EX_o2_e"], points=3).to_pandas()
    assert isinstance(df, pd.DataFrame) and len(df) == 9
    assert list(df.columns) == ["EX_glc__D_e", "EX_o2_e", "min", "max", "carbon_yield_min", "carbon_yield_max"]
    assert df["max"].isna().any()  # some combinations are infeasible


def test_phase_plane(model):
    # cobrapy's flux_maximum; None where infeasible
    growth = [0.0, 0.4575444504, 0.8326136427, 0.2116629497, None, 0.0219359882, 0.4794804387, 0.1150003187,
              None, None, 0.0438719764, 0.0183376877, None, None, None, None]  # fmt: skip
    plane = model.phase_plane("EX_glc__D_e", "EX_o2_e", points=4)
    assert plane.x == ("EX_glc__D_e", "EX_o2_e") and len(plane) == 16
    assert plane.axis(1) == pytest.approx([-60.0, -40.0, -20.0, 0.0])
    for p, z in zip(plane, growth):
        assert p.objective == (None if z is None else pytest.approx(z, abs=1e-7))
    p = plane.at(0, 2)
    assert p.x == pytest.approx((-10.0, -20.0)) and p.objective == plane[2].objective
    assert len(p.shadow_prices) == 72 and math.isfinite(p.shadow_prices["glc__D_e"])
    assert all(math.isfinite(s) for s in p.slopes)
    assert plane[4].objective is None and plane[4].shadow_prices == {}


def test_phase_plane_numpy_and_pandas(model):
    np = pytest.importorskip("numpy")
    pd = pytest.importorskip("pandas")
    plane = model.phase_plane("EX_glc__D_e", "EX_o2_e", points=4)
    grid = plane.to_numpy()
    assert grid.shape == (4, 4) and np.isnan(grid[1, 0]) and grid[0, 2] == pytest.approx(0.8326136427)
    assert np.array_equal(np.asarray(plane), grid, equal_nan=True)
    df = plane.to_pandas()
    assert isinstance(df, pd.DataFrame) and len(df) == 16
    assert list(df.columns) == ["EX_glc__D_e", "EX_o2_e", "objective", "slope_x", "slope_y"]


def test_minimal_medium(model):
    # cobrapy's minimal_medium(model, 0.1)
    medium = model.minimal_medium(growth=0.1)
    assert medium.total == pytest.approx(6.7870575, rel=1e-7)
    assert list(medium) == ["EX_glc__D_e", "EX_nh4_e", "EX_o2_e", "EX_pi_e"] == medium.keys()
    assert medium["EX_nh4_e"] == pytest.approx(0.54528, rel=1e-7)
    assert dict(medium.items())["EX_pi_e"] == pytest.approx(0.36787, rel=1e-7)
    assert medium["EX_co2_e"] == 0.0 and "EX_co2_e" not in medium and medium.get("EX_co2_e") is None
    with pytest.raises(KeyError):
        medium["EX_nope"]
    assert model.minimal_medium(0.5).total == pytest.approx(22.74862083333335, rel=1e-7)
    # without oxygen: anaerobic growth needs only three uptakes
    fewest = model.minimal_medium(growth=0.1, minimize_components=True)
    assert fewest.keys() == ["EX_glc__D_e", "EX_nh4_e", "EX_pi_e"]
    media = model.minimal_medium(growth=0.1, alternatives=5)
    assert isinstance(media, list) and len(media) == 1 and media[0].keys() == fewest.keys()
    with pytest.raises(fluxome.Infeasible):
        model.minimal_medium(growth=1.0)


def test_minimal_medium_pandas(model):
    pd = pytest.importorskip("pandas")
    s = model.minimal_medium().to_pandas()
    assert isinstance(s, pd.Series) and s.sum() == pytest.approx(6.7870575, rel=1e-7)


def test_gapfill(model):
    draft = model.copy()
    # without enolase and phosphoglycerate mutase, glucose can't reach pyruvate
    draft.remove_reactions(["ENO", "PGM"])
    universal = fluxome.Model("universal")
    for rid in ["ENO", "PGM"]:
        universal.add_reaction(rid, model.reactions[rid].equation)
    universal.add_reaction("BYPASS", "3pg_c -> pep_c + h2o_c")
    universal.add_reaction("DECOY", "pyr_c -> lac__D_c")
    assert draft.gapfill(universal, growth=0.5, alternatives=3) == [["BYPASS"], ["ENO", "PGM"]]
    assert draft.gapfill(universal, growth=0.5) == [["BYPASS"]]
    draft.add_reaction("BYPASS", "3pg_c -> pep_c + h2o_c")
    assert draft.fba().objective > 0.5


def test_dfba(model):
    run = model.dfba(
        {"EX_glc__D_e": 15.0, "EX_ac_e": 0.0},
        uptake={"EX_glc__D_e": (10.0, 0.015)},
        biomass=0.01,
        step=0.05,
        until=16.0,
    )
    assert run.exchanges == ["EX_glc__D_e", "EX_ac_e"]
    times, biomass, glucose = run.times, run.biomass, run.concentrations["EX_glc__D_e"]
    assert len(times) == len(biomass) == len(run.growth) == len(glucose) == len(run)
    # exponential phase at the FBA growth rate; glucose runs out before the end
    assert run.growth[0] == pytest.approx(0.8739, abs=1e-3)
    assert glucose[-1] < 1e-6 and times[-1] < 16.0
    assert 0.08 < (biomass[-1] - biomass[0]) / 15.0 < 0.1
    assert all(b >= a for a, b in zip(biomass, biomass[1:]))
    with pytest.raises(ValueError, match="untracked"):
        model.dfba({"EX_ac_e": 0.0}, uptake={"EX_glc__D_e": (10.0, 0.015)})
    with pytest.raises(KeyError):
        model.dfba({"EX_nope": 1.0})


def test_dfba_pandas(model):
    pd = pytest.importorskip("pandas")
    df = model.dfba({"EX_glc__D_e": 15.0}, step=0.5, until=2.0).to_pandas()
    assert isinstance(df, pd.DataFrame) and df.index.name == "time"
    assert list(df.columns) == ["biomass", "growth", "EX_glc__D_e"] and list(df.index) == [0.0, 0.5, 1.0, 1.5, 2.0]


def test_loopless_fva_and_fastcore(model):
    plain = model.fva(fraction=0.0)
    ll = model.fva(fraction=0.0, loopless=True)
    assert plain["FRD7"][1] > 900
    assert math.isclose(ll["FRD7"][1], 15.0411429, abs_tol=1e-5)
    consistent = model.fastcc()
    assert len(consistent) == len(model.reactions) - 8
    with model:
        model.remove_reactions([r for r in model.reactions.ids() if r not in consistent])
        kept = model.fastcore(["PGK", "PYK", "BIOMASS_Ecoli_core_w_GAM"])
        assert {"PGK", "PYK", "BIOMASS_Ecoli_core_w_GAM"} <= set(kept)
        assert len(kept) < len(model.reactions)
    assert len(model.reactions) == 95


def test_optknock(model):
    d = model.optknock("EX_succ_e", max_knockouts=2, min_growth=0.1)
    assert sorted(d["knockouts"]) == ["CO2t", "PGI"]
    assert math.isclose(d["production"], 9.6076, abs_tol=1e-3)
    assert d["guaranteed"] <= d["production"] + 1e-9


def test_steadycom(model):
    r = fluxome.steadycom({"a": model, "b": model.copy()})
    assert math.isclose(r["growth"], GROWTH, abs_tol=1e-5)
    assert math.isclose(sum(r["abundances"].values()), 1.0, abs_tol=1e-6)


def test_add_reaction_uses_bracketed_ids(tmp_path):
    """COBRA Toolbox and RAVEN models name metabolites `x[c]`: an equation
    naming one uses it rather than adding a disconnected `x_c` (#47)."""
    (tmp_path / "m.json").write_text(
        '{"id": "m", "genes": [], "compartments": {"c": "cytosol"},'
        ' "metabolites": [{"id": "x[c]", "compartment": "c"}],'
        ' "reactions": [{"id": "in", "metabolites": {"x[c]": 1}, "lower_bound": 0, "upper_bound": 3}]}'
    )
    m = fluxome.read(tmp_path / "m.json")
    r = m.add_reaction("DM_x", "x[c] ->", bounds=(0, 1000))
    assert r.metabolites == {"x[c]": -1.0}
    m.objective = "DM_x"
    assert m.fba().objective == pytest.approx(3.0)
    # no metabolite with that id: the BiGG reading, y[c] is y_c
    assert m.add_reaction("DM_y", "y[c] ->").metabolites == {"y_c": -1.0}


def test_export_warning_can_stop_replacement(model, tmp_path):
    dest = tmp_path / "saved.mat.gz"
    dest.write_bytes(b"original")
    model.genes["b2926"].notes = {"source": "example"}
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        with pytest.raises(UserWarning, match="MAT omits metadata"):
            model.write(dest)
    assert dest.read_bytes() == b"original"


def test_model_metadata_and_copy(model, tmp_path):
    model.notes = {"source": "A & B", "tags": ["one", "two"]}
    model.annotation = {"doi": "10.123/example", "sbo": "SBO:0000001"}
    copy_model = model.copy()
    copy_model.notes = {}
    assert model.notes["source"] == "A & B"
    for ext in ("json.gz", "xml.gz"):
        path = tmp_path / f"metadata.{ext}"
        model.write(path)
        back = fluxome.read(path)
        assert back.notes == model.notes
        assert back.annotation == model.annotation
