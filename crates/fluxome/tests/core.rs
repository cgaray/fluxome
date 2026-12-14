//! Analyses on BiGG's e_coli_core (tests/data, as downloaded from BiGG) and
//! small hand-checked networks. Reference values are cobrapy's.

mod common;

use std::path::Path;

use fluxome::{Error, Model, Reaction, io};

const GROWTH: f64 = 0.8739215069684307;

fn ecoli(ext: &str) -> Model {
    fluxome::read(Path::new(env!("CARGO_MANIFEST_DIR")).join(format!("tests/data/e_coli_core.{ext}"))).unwrap()
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol * b.abs().max(1.0)
}

#[test]
fn reads_json_and_sbml_alike() {
    let j = ecoli("json");
    let s = ecoli("xml");
    for m in [&j, &s] {
        assert_eq!(m.num_reactions(), 95);
        assert_eq!(m.num_metabolites(), 72);
        assert_eq!(m.num_genes(), 137);
        assert!(m.maximize);
    }
    for (a, b) in j.reactions().iter().zip(s.reactions()) {
        assert_eq!(a.id, b.id);
        assert_eq!((a.lower_bound, a.upper_bound), (b.lower_bound, b.upper_bound), "{}", a.id);
        assert_eq!(a.objective_coefficient, b.objective_coefficient, "{}", a.id);
        let named = |m: &Model, r: &Reaction| {
            let mut v: Vec<(String, f64)> = r.metabolites.iter().map(|&(i, c)| (m.metabolites()[i].id.clone(), c)).collect();
            v.sort_by(|x, y| x.0.cmp(&y.0));
            v
        };
        assert_eq!(named(&j, a), named(&s, b), "{}", a.id);
    }
    let pfk = j.require_reaction("PFK").unwrap();
    assert_eq!(j.gene_rule(pfk), s.gene_rule(pfk));
    let glc = &s.metabolites()[s.require_metabolite("glc__D_e").unwrap()];
    assert_eq!(glc.formula.as_deref(), Some("C6H12O6"));
    assert_eq!(glc.charge, Some(0));
    assert!(glc.annotation.contains_key("bigg.metabolite"));
}

#[test]
fn json_round_trip() {
    let m = ecoli("json");
    let back = io::json::parse(&io::json::to_string(&m).unwrap()).unwrap();
    common::assert_same(&m, &back, "json");
}

/// Numbers read exactly (as Python's json does), so that a model written and
/// read back is bit for bit the same. serde_json's default parser can be one
/// unit in the last place off; fuzzing found this bound.
#[test]
fn json_numbers_read_exactly() {
    let digits = "17777000000000000000000000000000000000000000000000000000000000000000000000000000000000000001024819115206085812";
    let text = format!(
        r#"{{"metabolites": [{{"id": "a"}}], "reactions": [{{"id": "EX_a", "metabolites": {{"a": -1}}, "lower_bound": 0, "upper_bound": {digits}}}], "genes": []}}"#
    );
    let m = io::json::parse(&text).unwrap();
    assert_eq!(m.reactions()[0].upper_bound, 1.7777e109);
    let back = io::json::parse(&io::json::to_string(&m).unwrap()).unwrap();
    assert_eq!(back.reactions()[0].upper_bound.to_bits(), m.reactions()[0].upper_bound.to_bits());
}

#[test]
fn json_infinite_bounds_and_null_names() {
    // cobrapy writes infinite bounds as "inf"/"-inf"; older files have null (#5)
    let mut m = ecoli("json");
    let j = m.require_reaction("PGK").unwrap();
    m.reactions_mut()[j].lower_bound = f64::NEG_INFINITY;
    m.reactions_mut()[j].upper_bound = f64::INFINITY;
    let text = io::json::to_string(&m).unwrap();
    assert!(text.contains("\"lower_bound\": \"-inf\"") && text.contains("\"upper_bound\": \"inf\""));
    let back = io::json::parse(&text).unwrap();
    assert_eq!(back.reactions()[j].lower_bound, f64::NEG_INFINITY);
    assert_eq!(back.reactions()[j].upper_bound, f64::INFINITY);
    let nulls = text
        .replace("\"lower_bound\": \"-inf\"", "\"lower_bound\": null")
        .replace("\"upper_bound\": \"inf\"", "\"upper_bound\": null")
        .replace("\"name\": \"Phosphoglycerate kinase\"", "\"name\": null");
    let back = io::json::parse(&nulls).unwrap();
    assert_eq!((back.reactions()[j].lower_bound, back.reactions()[j].upper_bound), (f64::NEG_INFINITY, f64::INFINITY));
    assert_eq!(back.reactions()[j].name, "");
    assert!(io::json::parse(&text.replace("\"lower_bound\": \"-inf\"", "\"lower_bound\": \"lots\"")).is_err());
}

#[test]
fn unknown_ids_suggest_the_closest() {
    let m = ecoli("json");
    let err = m.require_reaction("pgk").unwrap_err();
    assert!(matches!(&err, Error::NotFound { kind: "reaction", suggestion: Some(s), .. } if s == "PGK"), "{err}");
    assert_eq!(err.to_string(), r#"no reaction "pgk" (did you mean "PGK"?)"#);
    let err = m.fva().reactions(["EX_glc_D_e"]).run().unwrap_err();
    assert!(err.to_string().contains(r#"did you mean "EX_glc__D_e"?"#), "{err}");
    assert!(m.require_gene(1000).is_err());
}

#[test]
fn ecoli_fba_and_pfba() {
    for ext in ["json", "xml"] {
        let m = ecoli(ext);
        let sol = m.fba().unwrap();
        assert!(close(sol.objective, GROWTH, 1e-7), "{}", sol.objective);
        assert_eq!(sol["EX_glc__D_e"], sol[m.require_reaction("EX_glc__D_e").unwrap()]);
        assert!(close(sol.flux("EX_glc__D_e").unwrap(), -10.0, 1e-9));
        assert!(sol.flux("nope").is_err());
        assert_eq!(sol.iter().len(), 95);
        assert!(sol.active().all(|(_, v)| v.abs() > 1e-9));
        assert!(sol.shadow_price("atp_c").is_ok());

        let p = m.pfba().run().unwrap();
        // at the optimum itself, not a rounding tolerance below it (#51)
        assert!((p.objective - sol.objective).abs() <= 1e-12, "{} {}", p.objective, sol.objective);
        assert!(close(p.total_flux(), 518.4220855, 1e-6), "{}", p.total_flux());
        let relaxed = m.pfba().fraction(0.5).run().unwrap();
        assert!(relaxed.total_flux() < p.total_flux() && close(relaxed.objective, 0.5 * GROWTH, 1e-6));
        assert!(m.pfba().fraction(1.5).run().is_err());
    }
}

#[test]
fn ecoli_fva() {
    let m = ecoli("json");
    let r = m.fva().run().unwrap();
    let (lo, hi) = r["BIOMASS_Ecoli_core_w_GAM"];
    assert!(close(lo, GROWTH, 1e-6) && close(hi, GROWTH, 1e-6));
    // glucose uptake is pinned at the optimum
    let (lo, hi) = r.range("EX_glc__D_e").unwrap();
    assert!(close(lo, -10.0, 1e-6) && close(hi, -10.0, 1e-6), "{lo} {hi}");
    // every range contains the (optimal) pFBA fluxes
    let p = m.pfba().run().unwrap();
    for (id, lo, hi) in r.iter() {
        let v = p[id];
        assert!(lo <= v + 1e-6 && v <= hi + 1e-6, "{id}: {v} not in [{lo}, {hi}]");
    }

    // the whole feasible space: FBA's optimum is the biomass maximum
    let r0 = m.fva().fraction(0.0).reactions(["BIOMASS_Ecoli_core_w_GAM", "PGI"]).run().unwrap();
    assert_eq!(r0.iter().len(), 2);
    let (lo, hi) = r0["BIOMASS_Ecoli_core_w_GAM"];
    assert!(close(hi, GROWTH, 1e-6) && lo.abs() < 1e-9);
    assert!(r0.range("PFK").is_err());
    assert!(m.fva().fraction(-0.1).run().is_err());
}

#[test]
fn ecoli_deletions() {
    let m = ecoli("json");
    let genes = m.deletions().run().unwrap();
    assert_eq!(genes.len(), 137);
    assert!(close(genes.wild_type, GROWTH, 1e-9));
    let growth = |id: &str| genes.get(id).unwrap().objective.unwrap_or(0.0);
    // gapA (GAPD) is essential on glucose, pgi is not
    assert!(growth("b1779").abs() < 1e-6);
    assert!(growth("b4025") > 0.8 && growth("b4025") < GROWTH);
    // aqpZ (b0875) has an isozyme, so H2Ot keeps running
    assert!(close(growth("b0875"), GROWTH, 1e-6));
    // cobrapy's seven essential genes
    let mut essential: Vec<String> = genes.lethal(0.01).map(|d| d.to_string()).collect();
    essential.sort();
    assert_eq!(essential, ["b0720", "b1136", "b1779", "b2415", "b2416", "b2779", "b2926"]);

    let rxns = m.deletions().reactions().only(["BIOMASS_Ecoli_core_w_GAM", "ATPM"]).run().unwrap();
    assert!(rxns.get("BIOMASS_Ecoli_core_w_GAM").unwrap().is_lethal(0.01));
    // without the maintenance drain the cell grows faster
    assert!(rxns.get("ATPM").unwrap().relative.unwrap() > 1.0);

    // isozymes: both PFK genes (b3916, b1723) must go for PFK to stop
    let pfk = m.require_reaction("PFK").unwrap();
    let pair = [m.require_gene("b3916").unwrap(), m.require_gene("b1723").unwrap()];
    assert_eq!(m.reactions_disabled_by(&pair[..1]), Vec::<usize>::new());
    assert_eq!(m.reactions_disabled_by(&pair), vec![pfk]);
    let both = m.deletions().only(["b3916", "b1723", "b4025"]).pairs().run().unwrap();
    assert_eq!(both.len(), 3);
    assert_eq!(both.deletions[0].to_string(), "b3916+b1723");
    assert!(m.deletions().only(["b9999"]).run().is_err());
}

/// A -> B directly, or through C in two steps; B is exported.
fn toy() -> Model {
    let mut m = Model::new("toy");
    m.reaction("in", "-> a").unwrap().upper(10.0);
    m.reaction("direct", "a -> b").unwrap();
    m.reaction("via1", "a -> c").unwrap();
    m.reaction("via2", "c -> b").unwrap();
    m.reaction("out", "b ->").unwrap();
    m.maximize("out").unwrap();
    m
}

#[test]
fn toy_network() {
    let m = toy();
    assert_eq!(m.fba().unwrap().objective, 10.0);
    // pFBA takes the direct route: 10 in, 10 direct, 10 out
    let p = m.pfba().run().unwrap();
    assert!(close(p.total_flux(), 30.0, 1e-7), "{:?}", p.fluxes);
    let r = m.fva().run().unwrap();
    assert!(close(r["direct"].0, 0.0, 1e-7) && close(r["direct"].1, 10.0, 1e-7));
    assert!(close(r["via1"].1, 10.0, 1e-7));
    // at half the optimum, the export ranges over [5, 10]
    let r = m.fva().fraction(0.5).run().unwrap();
    assert!(close(r["out"].0, 5.0, 1e-7) && close(r["out"].1, 10.0, 1e-7), "{:?}", r["out"]);
    // deleting "direct" leaves the detour
    let d = m.deletions().reactions().only(["direct"]).run().unwrap();
    assert!(close(d.deletions[0].objective.unwrap(), 10.0, 1e-7));
    let d = m.deletions().reactions().only(["direct", "via1"]).pairs().run().unwrap();
    assert!(d.deletions[0].objective.unwrap().abs() < 1e-7);

    // a re-solved problem by id, with ranges
    let mut lp = m.problem();
    lp.set_bounds("in", ..=4.0).unwrap();
    assert!(close(lp.optimize().unwrap(), 4.0, 1e-9));
    assert!(lp.set_bounds("in", 5.0..=1.0).is_err());
    lp.set_bounds("in", 0.0).unwrap();
    lp.minimize("out").unwrap();
    assert_eq!(lp.optimize().unwrap(), 0.0);
}

#[test]
fn infeasible_and_unbounded() {
    let mut m = toy();
    m.reaction_mut("out").unwrap().lower(20.0);
    let err = m.fba().unwrap_err();
    assert!(err.is_infeasible() && !err.is_unbounded(), "{err}");

    // equations default to bounds of ±1000; without them the export is unlimited
    let mut m = toy();
    for r in m.reactions_mut().iter_mut() {
        r.upper_bound = f64::INFINITY;
    }
    assert!(m.fba().unwrap_err().is_unbounded());
    // FVA reports unbounded directions as infinite
    let r = m.fva().fraction(0.0).reactions(["out"]).run().unwrap();
    assert_eq!(r["out"], (0.0, f64::INFINITY));
}

#[test]
fn constraints_limit_fluxes() {
    // a shared capacity on both routes into b
    let mut m = toy();
    m.constrain("pool", [("direct", 1.0), ("via2", 1.0)], ..=4.0).unwrap();
    let sol = m.fba().unwrap();
    assert!(close(sol.objective, 4.0, 1e-9));
    assert!(close(sol.dual("pool").unwrap().abs(), 1.0, 1e-9));
    assert!(close(m.fva().run().unwrap()["in"].1, 4.0, 1e-7));

    // on e_coli_core, a constraint on glucose uptake acts like its bound
    let mut a = ecoli("json");
    let mut b = a.clone();
    b.reaction_mut("EX_glc__D_e").unwrap().lower(-5.0);
    a.constrain("glc_cap", [("EX_glc__D_e", -1.0)], ..=5.0).unwrap();
    let (za, zb) = (a.fba().unwrap().objective, b.fba().unwrap().objective);
    assert!(close(za, zb, 1e-9) && za < 0.6 * GROWTH, "{za} {zb}");

    // invalid constraints are rejected
    assert!(a.constrain("bad", [("PGK", 1.0)], (1.0, 0.0)).is_err());
    assert!(a.constrain("glc_cap", [("PGK", 1.0)], ..).is_err());
    assert!(a.constrain("typo", [("PGKK", 1.0)], ..).is_err());

    // JSON keeps them, infinite bounds included
    let back = io::json::parse(&io::json::to_string(&a).unwrap()).unwrap();
    assert_eq!(back.constraints(), a.constraints());
    assert!(!io::json::to_string(&ecoli("json")).unwrap().contains("\"constraints\""));
}

#[test]
fn building_with_equations() {
    let mut m = Model::new("toy");
    m.reaction("uptake", "-> A").unwrap().upper(10.0);
    m.reaction("direct", "A -> B").unwrap().rule("g1 or g2").unwrap();
    m.reaction("detour", "2 A <=> C").unwrap().rule("g3 and g4").unwrap().name("two-step route");
    m.reaction("join", "C -> 2 B").unwrap();
    m.reaction("export", "B ->").unwrap();
    m.maximize("export").unwrap();
    assert_eq!(m.num_metabolites(), 3);
    assert_eq!(m.num_genes(), 4);
    assert_eq!(m.gene_rule(1), "g1 or g2");
    assert_eq!(m.reactions()[2].name, "two-step route");
    assert_eq!(m.equation("detour").unwrap(), "2 A <=> C");
    assert!(close(m.fba().unwrap().objective, 10.0, 1e-9));
    // losing both isozymes leaves the detour
    let d = m.deletions().only(["g1", "g2"]).pairs().run().unwrap();
    assert!(close(d.deletions[0].objective.unwrap(), 10.0, 1e-7));
    assert!(matches!(m.reaction("bad", "A + B"), Err(Error::Equation { .. })));
    assert!(m.reaction("direct", "A -> B").is_err());
    assert!(m.reaction_mut("direct").unwrap().rule("g1 or").is_err());
}

#[test]
fn sbml_fbc_v3_constraints() {
    let sbml = r#"<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" xmlns:fbc="http://www.sbml.org/sbml/level3/version1/fbc/version3" level="3" version="2" fbc:required="false">
  <model id="v3" fbc:strict="true">
    <listOfCompartments><compartment id="c" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="M_a" compartment="c" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="zero" value="0" constant="true"/>
      <parameter id="ub" value="1000" constant="true"/>
      <parameter id="cap" value="3" constant="true"/>
      <parameter id="w" value="0.5" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="R_in" reversible="false" fbc:lowerFluxBound="zero" fbc:upperFluxBound="ub">
        <listOfProducts><speciesReference species="M_a" stoichiometry="1" constant="true"/></listOfProducts>
      </reaction>
      <reaction id="R_out" reversible="false" fbc:lowerFluxBound="zero" fbc:upperFluxBound="ub">
        <listOfReactants><speciesReference species="M_a" stoichiometry="1" constant="true"/></listOfReactants>
      </reaction>
    </listOfReactions>
    <fbc:listOfObjectives fbc:activeObjective="obj">
      <fbc:objective fbc:id="obj" fbc:type="maximize">
        <fbc:listOfFluxObjectives><fbc:fluxObjective fbc:reaction="R_out" fbc:coefficient="1"/></fbc:listOfFluxObjectives>
      </fbc:objective>
    </fbc:listOfObjectives>
    <fbc:listOfUserDefinedConstraints>
      <fbc:userDefinedConstraint fbc:id="pool" fbc:lowerBound="zero" fbc:upperBound="cap">
        <fbc:listOfUserDefinedConstraintComponents>
          <fbc:userDefinedConstraintComponent fbc:coefficient="w" fbc:variable="R_in" fbc:variableType="linear"/>
        </fbc:listOfUserDefinedConstraintComponents>
      </fbc:userDefinedConstraint>
      <fbc:userDefinedConstraint fbc:id="quad" fbc:upperBound="cap">
        <fbc:listOfUserDefinedConstraintComponents>
          <fbc:userDefinedConstraintComponent fbc:coefficient="1" fbc:variable="R_in" fbc:variable2="R_out" fbc:variableType="quadratic"/>
        </fbc:listOfUserDefinedConstraintComponents>
      </fbc:userDefinedConstraint>
    </fbc:listOfUserDefinedConstraints>
  </model>
</sbml>"#;
    let read = io::sbml::parse_with(sbml, &Default::default()).unwrap();
    let m = read.model;
    assert_eq!(m.constraints().len(), 1);
    let c = &m.constraints()[0];
    assert_eq!((c.id.as_str(), c.lower_bound, c.upper_bound), ("pool", 0.0, 3.0));
    assert_eq!(c.reactions, vec![(m.require_reaction("in").unwrap(), 0.5)]);
    assert!(read.warnings.iter().any(|w| w.contains("quad") && w.contains("quadratic")), "{:?}", read.warnings);
    // 0.5 * in <= 3
    assert!(close(m.fba().unwrap().objective, 6.0, 1e-9));
}

/// Deleting g1 alone is infeasible (R1 must take up R0's forced flux), but
/// deleting g0 too also removes R0, which makes the pair feasible again. A
/// pair scan must not carry the single's infeasibility over (it once did).
#[test]
fn pair_deletion_can_undo_an_infeasible_single() -> Result<(), Error> {
    let mut m = Model::new("forced");
    m.reaction("R0", "-> a")?.bounds((2.0, 2.0)).rule("g0")?;
    m.reaction("R1", "a ->")?.bounds((0.0, 10.0)).rule("g1")?;
    m.reaction("EX_a", "a <=>")?.bounds((-10.0, 0.0));
    m.maximize("R0")?;
    let single = m.deletions().run()?;
    assert_eq!(single.get("g1").unwrap().objective, None);
    let pair = m.deletions().pairs().run()?;
    assert_eq!(pair.deletions[0].objective, Some(0.0));
    Ok(())
}

#[test]
fn pair_deletions_match_brute_force() {
    let m = ecoli("json");
    let genes: Vec<&str> = m.genes().iter().take(45).map(|g| g.id.as_str()).collect();
    let scan = m.deletions().only(genes.iter().copied()).pairs().run().unwrap();
    assert_eq!(scan.len(), 45 * 44 / 2);
    for d in &scan {
        let direct = match m.without_genes(&d.ids).unwrap().fba() {
            Ok(s) => Some(s.objective),
            Err(e) if e.is_infeasible() => None,
            Err(e) => panic!("{e}"),
        };
        match (d.objective, direct) {
            (Some(a), Some(b)) => assert!(close(a, b, 1e-7), "{d}: {a} vs {b}"),
            (a, b) => assert_eq!(a.is_some(), b.is_some(), "{d}"),
        }
    }
}

#[test]
fn bad_arguments_are_errors() {
    // #11: each of these used to succeed with a meaningless result
    let mut m = ecoli("json");
    let n = m.num_metabolites();
    // a failing Model::reaction adds nothing
    assert!(m.reaction("PGK", "new_a + new_b -> new_c").is_err());
    assert_eq!(m.num_metabolites(), n);
    let wt = m.pfba().run().unwrap();
    for delta in [-1.0, f64::NAN] {
        assert!(m.room(&wt).delta(delta).linear().run().unwrap_err().to_string().contains("delta"));
    }
    let glc = "EX_glc__D_e";
    for c in [f64::NAN, f64::INFINITY, -1.0] {
        assert!(m.dfba().metabolite(glc, c).run().is_err(), "{c}");
    }
    assert!(m.dfba().metabolite(glc, 10.0).until(f64::INFINITY).run().is_err());
    assert!(m.dfba().metabolite(glc, 10.0).uptake(glc, 10.0, 0.0).run().unwrap_err().to_string().contains("Km"));
    assert!(m.phase_plane(glc, glc).run().unwrap_err().to_string().contains("twice"));
}

#[test]
fn mat_text_beyond_ascii() {
    // non-ASCII text is written as UTF-8, which scipy (cobrapy) decodes (#11)
    let mut m = ecoli("json");
    let j = m.require_reaction("PGK").unwrap();
    m.reactions_mut()[j].name = "α-kinase ü ✓".into();
    let back = io::mat::parse_with(&io::mat::to_bytes(&m).unwrap(), &Default::default()).unwrap().model;
    assert_eq!(back.reactions()[j].name, "α-kinase ü ✓");
}

#[test]
fn coefficients_must_be_finite() {
    // the LP can't hold NaN or infinite coefficients: refuse them on input (#6)
    let mut m = ecoli("json");
    let j = m.require_reaction("PGK").unwrap();
    let mut r = m.reactions()[j].clone();
    r.id = "PGK2".into();
    r.metabolites[0].1 = f64::NAN;
    let e = m.add_reaction(r.clone()).unwrap_err().to_string();
    assert!(e.contains("PGK2") && e.contains("stoichiometric coefficient NaN"), "{e}");
    r.metabolites[0].1 = 1.0;
    r.objective_coefficient = f64::INFINITY;
    assert!(m.add_reaction(r).unwrap_err().to_string().contains("objective coefficient inf"));
    let e = m.set_objective([("PGK", f64::NAN)], true).unwrap_err().to_string();
    assert!(e.contains("\"PGK\"") && e.contains("NaN"), "{e}");
    assert!(m.constrain("c", [("PGK", f64::NEG_INFINITY)], ..=1.0).is_err());
    let mut p = m.problem();
    assert!(p.set_objective([("PGK", f64::NAN)], true).is_err());
    // nothing above changed the model
    assert!(m.fba().is_ok() && m.reaction_index("PGK2").is_none() && m.constraints().is_empty());
    let sbml = io::sbml::to_string(&m).unwrap().replacen("stoichiometry=\"1\"", "stoichiometry=\"NaN\"", 1);
    assert!(io::sbml::parse(&sbml).unwrap_err().to_string().contains("stoichiometric coefficient NaN"));
}

/// A model's fields are public, so they can hold numbers no LP can (the
/// readers and setters refuse them). Every analysis returns an error for
/// these instead of panicking in the solver.
#[test]
fn analyses_refuse_numbers_set_directly() {
    type Corrupt = fn(&mut Model);
    let corruptions: [(&str, Corrupt); 9] = [
        ("lower bound +inf", |m| m.reactions_mut()[0].lower_bound = f64::INFINITY),
        ("upper bound -inf", |m| m.reactions_mut()[0].upper_bound = f64::NEG_INFINITY),
        ("NaN lower bound", |m| m.reactions_mut()[0].lower_bound = f64::NAN),
        ("lower above upper", |m| {
            let r = &mut m.reactions_mut()[0];
            (r.lower_bound, r.upper_bound) = (5.0, 1.0);
        }),
        ("NaN objective", |m| m.reactions_mut()[0].objective_coefficient = f64::NAN),
        ("infinite stoichiometry", |m| m.reactions_mut()[0].metabolites[0].1 = f64::INFINITY),
        ("metabolite index out of range", |m| m.reactions_mut()[0].metabolites[0].0 = 1_000_000),
        ("constraint lower above upper", |m| {
            let pgi = m.require_reaction("PGI").unwrap();
            m.add_constraint(fluxome::Constraint {
                id: "c".into(),
                reactions: vec![(pgi, 1.0)],
                upper_bound: 10.0,
                ..Default::default()
            })
            .unwrap();
            let mut constraints = m.constraints_mut();
            let c = constraints.last_mut().unwrap();
            (c.lower_bound, c.upper_bound) = (10.0, 0.0);
        }),
        ("constraint reaction out of range", |m| {
            let pgi = m.require_reaction("PGI").unwrap();
            m.add_constraint(fluxome::Constraint {
                id: "c".into(),
                reactions: vec![(pgi, 1.0)],
                upper_bound: 10.0,
                ..Default::default()
            })
            .unwrap();
            m.constraints_mut().last_mut().unwrap().reactions[0].0 = 1_000_000;
        }),
    ];
    for (what, corrupt) in corruptions {
        let mut m = ecoli("json");
        corrupt(&mut m);
        let fails = |name: &str, r: Result<(), Error>| assert!(matches!(r, Err(Error::Model(_))), "{what}: {name} gave {r:?}");
        fails("fba", m.fba().map(drop));
        fails("pfba", m.pfba().run().map(drop));
        fails("fva", m.fva().run().map(drop));
        fails("deletions", m.deletions().run().map(drop));
        fails("envelope", m.envelope("EX_ac_e").run().map(drop));
    }
}

/// Inputs that used to give a confusing answer instead of an error.
#[test]
fn ambiguous_inputs_are_errors() {
    let m = ecoli("json");
    let mut no_objective = m.clone();
    for r in no_objective.reactions_mut().iter_mut() {
        r.objective_coefficient = 0.0;
    }
    let e = no_objective.deletions().run().unwrap_err();
    assert!(e.to_string().contains("no objective"), "{e}");

    let mut twice = m.clone();
    let e = twice.set_objective([("PFK", 1.0), ("PFK", 1.0)], true).unwrap_err();
    assert!(e.to_string().contains("names reaction \"PFK\" twice"), "{e}");
    let e = fluxome::FluxProblem::new(&m).set_objective([("PFK", 1.0), ("PFK", 2.0)], true).unwrap_err();
    assert!(e.to_string().contains("twice"), "{e}");

    let e = m.dfba().metabolite("EX_glc__D_e", 10.0).metabolite("EX_glc__D_e", 5.0).run().unwrap_err();
    assert!(e.to_string().contains("tracked twice"), "{e}");
    let e = m
        .dfba()
        .metabolite("EX_glc__D_e", 10.0)
        .uptake("EX_glc__D_e", 10.0, 0.01)
        .uptake("EX_glc__D_e", 5.0, 0.01)
        .run()
        .unwrap_err();
    assert!(e.to_string().contains("twice"), "{e}");

    let e = fluxome::Community::new([("a", &m), ("a", &m)]).unwrap_err();
    assert!(e.to_string().contains("used twice"), "{e}");

    let e = fluxome::read(std::env::temp_dir()).unwrap_err();
    assert!(e.to_string().contains("directory"), "{e}");
}

/// Changes through `reactions_mut()` keep the id lookups right: the lists
/// can't change length there, and renamed ids are looked up by their new
/// names.
#[test]
fn edits_keep_ids_in_step() {
    let mut m = ecoli("json");
    let pfk = m.require_reaction("PFK").unwrap();
    m.reactions_mut()[pfk].id = "PFK_renamed".into();
    assert_eq!(m.reaction_index("PFK_renamed"), Some(pfk));
    assert_eq!(m.reaction_index("PFK"), None);
    let mut genes = m.genes_mut();
    genes[0].id = "g_new".into();
    drop(genes);
    assert_eq!(m.gene_index("g_new"), Some(0));
    // removing still goes through the method, which renumbers
    m.remove_reactions(["PGI"]).unwrap();
    let pfl = m.require_reaction("PFL").unwrap();
    assert_eq!(m.reactions()[pfl].id, "PFL");
    assert!(m.fba().is_ok());

    let twice = std::panic::catch_unwind(|| {
        let mut m = ecoli("json");
        m.reactions_mut()[0].id = "PFL".into();
    });
    assert!(twice.is_err(), "two reactions named PFL");
}

#[test]
fn set_bounds_and_without() {
    let mut m = ecoli("json");
    m.set_bounds("EX_o2_e", 0.0..).unwrap();
    assert!((m.fba().unwrap().objective - 0.2116629).abs() < 1e-6);
    for bad in [(5.0, 1.0), (f64::INFINITY, f64::INFINITY), (f64::NAN, 1.0)] {
        assert!(matches!(m.set_bounds("PGI", bad), Err(Error::Model(_))), "{bad:?}");
    }
    assert!(m.set_bounds("nope", 0.0).is_err());
    // anaerobic, without PFL: as cobrapy
    let mutant = m.without(["PFL"]).unwrap();
    assert!((mutant.fba().unwrap().objective - 0.1799851).abs() < 1e-6);
    let lethal = ecoli("json").without(["b1779", "PFL"]).unwrap();
    assert!(lethal.fba().unwrap().objective.abs() < 1e-9);
    match ecoli("json").without(["b177"]) {
        Err(Error::NotFound { suggestion, .. }) => assert_eq!(suggestion.as_deref(), Some("b1773")),
        other => panic!("{other:?}"),
    }
}

#[test]
fn duplicate_constraint_terms_preserve_the_original_optimum() {
    for terms in
        [[1e16, 1., -1e16], [1e16, -1e16, 1.], [1., 1e16, -1e16], [1., -1e16, 1e16], [-1e16, 1., 1e16], [-1e16, 1e16, 1.]]
    {
        let mut m = Model::default();
        m.add_reaction(Reaction {
            id: "x".into(),
            lower_bound: 0.,
            upper_bound: 2.,
            objective_coefficient: 1.,
            ..Default::default()
        })
        .unwrap();
        m.constrain("cap", terms.map(|v| ("x", v)), ..=1.).unwrap();
        assert_eq!(m.problem().optimize().unwrap(), 1., "{terms:?}");
        assert_eq!(m.constraints()[0].reactions, [(0, 1.)]);
    }
}

#[test]
fn duplicate_terms_round_once_and_preserve_first_appearance() {
    let mut m = Model::default();
    for id in ["a", "b", "c"] {
        m.add_reaction(Reaction { id: id.into(), ..Default::default() }).unwrap();
    }
    let tiny = f64::from_bits(1);
    m.constrain("finite", [("c", 1e308), ("a", 1.), ("b", tiny), ("c", 1e308), ("a", -1.), ("c", -1e308)], ..=1.).unwrap();
    assert_eq!(m.constraints()[0].reactions, [(2, 1e308), (1, tiny)]);
    assert!(m.constrain("overflow", [("a", f64::MAX), ("a", f64::MAX)], ..=1.).is_err());
    assert_eq!(m.constraints().len(), 1);
}

#[test]
fn duplicate_equation_terms_are_combined_before_mutation() {
    let mut m = Model::default();
    m.reaction("alias", "10000000000000000 A[c] + A_c -> 10000000000000000 A[c]").unwrap();
    assert_eq!(m.reactions()[0].metabolites, [(0, -1.)]);
    assert!(m.reaction("bad", "B + 1e308 C + 1e308 C -> D").is_err());
    assert_eq!(m.metabolites().len(), 1);
    assert_eq!(m.reactions().len(), 1);
}

#[test]
fn invalid_bounds_preserve_the_previous_bounds_and_context() {
    let mut model = Model::default();
    model.add_reaction(Reaction { id: "x".into(), ..Default::default() }).unwrap();
    model.set_bounds("x", ..).unwrap();
    for pair in [(1., 0.), (f64::NAN, 0.), (0., f64::NAN), (f64::INFINITY, f64::INFINITY), (f64::NEG_INFINITY, f64::NEG_INFINITY)]
    {
        let err = model.set_bounds("x", pair).unwrap_err();
        assert!(err.to_string().contains("reaction \"x\" has bounds"));
        assert_eq!(model.problem().bounds("x").unwrap(), (f64::NEG_INFINITY, f64::INFINITY));
    }
}
