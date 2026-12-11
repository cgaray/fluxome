//! Writing SBML and reading it back.

use std::path::{Path, PathBuf};
use std::process::Command;

use fluxome::{Model, Reaction, io};

fn ecoli(ext: &str) -> Model {
    fluxome::read(Path::new(env!("CARGO_MANIFEST_DIR")).join(format!("tests/data/e_coli_core.{ext}"))).unwrap()
}

fn round_trip(m: &Model) -> Model {
    let text = io::sbml::to_string(m).unwrap();
    let read = io::sbml::parse_with(&text, &Default::default()).unwrap();
    assert!(read.warnings.is_empty(), "{:?}", read.warnings);
    read.model
}

/// A file in the temp directory, removed when dropped.
struct Temp(PathBuf);

impl Temp {
    fn new(name: &str) -> Temp {
        Temp(std::env::temp_dir().join(format!("fluxome-{}-{name}", std::process::id())))
    }
}

impl Drop for Temp {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

/// Everything equal, except that SBML lists a reaction's substrates before
/// its products, so stoichiometry is compared by metabolite.
fn assert_same(a: &Model, b: &Model) {
    assert_eq!((&a.id, &a.name, a.maximize), (&b.id, &b.name, b.maximize));
    assert_eq!(a.compartments(), b.compartments());
    assert_eq!(a.metabolites(), b.metabolites());
    assert_eq!(a.genes(), b.genes());
    assert_eq!(a.constraints(), b.constraints());
    assert_eq!(a.num_reactions(), b.num_reactions());
    let sorted = |r: &Reaction| {
        let mut r = r.clone();
        r.metabolites.sort_by_key(|&(i, _)| i);
        r
    };
    for (x, y) in a.reactions().iter().zip(b.reactions()) {
        assert_eq!(sorted(x), sorted(y), "{}", x.id);
    }
}

#[test]
fn ecoli_json_round_trip() {
    let mut m = ecoli("json");
    m.name = "E. coli <core> & \"friends\"".into();
    m.constrain("pool", [("PGK", -1.0), ("PYK", 0.5)], ..=12.0).unwrap();
    m.constrain("ratio", [("PFK", 1.0), ("FBP", -2.0)], (-1.5, 1e-9)).unwrap();
    m.constraints_mut()[1].name = "a ratio".into();
    assert!(m.reactions().iter().any(|r| !r.subsystem.is_empty()));
    assert!(m.genes().iter().any(|g| !g.annotation.is_empty()));

    let back = round_trip(&m);
    assert_same(&m, &back);
    assert_eq!(back.require_reaction("PFK").map(|j| back.gene_rule(j)).unwrap(), m.gene_rule(m.require_reaction("PFK").unwrap()));

    let (a, b) = (m.fba().unwrap(), back.fba().unwrap());
    assert!((a.objective - b.objective).abs() < 1e-9, "{} {}", a.objective, b.objective);
    let plain = ecoli("json");
    assert!((round_trip(&plain).fba().unwrap().objective - plain.fba().unwrap().objective).abs() < 1e-9);
}

#[test]
fn ecoli_sbml_round_trip() {
    let m = ecoli("xml");
    let back = round_trip(&m);
    assert_same(&m, &back);
    assert!((m.fba().unwrap().objective - back.fba().unwrap().objective).abs() < 1e-9);
}

#[test]
fn what_is_written() {
    let mut m = ecoli("json");
    let text = io::sbml::to_string(&m).unwrap();
    for s in [
        r#"xmlns:fbc="http://www.sbml.org/sbml/level3/version1/fbc/version2""#,
        r#"level="3" version="1""#,
        r#"fbc:strict="true""#,
        r#"<parameter id="cobra_default_lb" sboTerm="SBO:0000626" value="-1000""#,
        r#"<parameter id="R_ATPM_lower_bound" sboTerm="SBO:0000625" value="8.39""#,
        r#"<fbc:fluxObjective fbc:reaction="R_BIOMASS_Ecoli_core_w_GAM" fbc:coefficient="1"/>"#,
        r#"<groups:group groups:id="g1" groups:name=""#,
        r#"groups:kind="partonomy""#,
        r#"<rdf:li rdf:resource="https://identifiers.org/kegg.compound/C00031"/>"#,
        r#"fbc:charge="0" fbc:chemicalFormula="C6H12O6""#,
    ] {
        assert!(text.contains(s), "{s}");
    }
    assert!(!text.contains("UserDefinedConstraint") && !text.contains("fbc/version3"));
    assert!(!text.contains("cobra_plus_inf"));

    m.reaction_mut("PGK").unwrap().upper(f64::INFINITY);
    m.constrain("pool", [("PGK", 1.0)], ..=3.0).unwrap();
    let text = io::sbml::to_string(&m).unwrap();
    assert!(text.contains("fbc/version3") && text.contains("<fbc:userDefinedConstraint fbc:id=\"pool\""));
    assert!(text.contains(r#"<parameter id="cobra_plus_inf" sboTerm="SBO:0000626" value="INF""#));
    assert!(text.contains(r#"fbc:upperFluxBound="cobra_plus_inf""#));
}

/// Ids that need escaping, text that needs XML escaping, and the cases
/// e_coli_core lacks.
#[test]
fn awkward_models_round_trip() {
    let mut m = Model::new("my-model 1");
    m.maximize = false;
    m.reaction("EX_glc(e)", "-> glc-D[e]").unwrap().upper(f64::INFINITY).lower(-1e-7);
    m.reaction("x__65__y", "glc-D[e] => 2 a_").unwrap().rule("g-1 and (g.2 or 3g) and (ü or g-1)").unwrap();
    m.reaction("3pg", "2 a_ <=> M_dup").unwrap().name("a & b <c> \"d\" 'e'\nf").lower(f64::NEG_INFINITY);
    m.reaction("R_dup", "M_dup ->").unwrap().upper(123456789.123).rule("ü").unwrap();
    m.set_objective([("R_dup", 2.5), ("3pg", -1.0)], false).unwrap();
    for (i, met) in m.metabolites_mut().iter_mut().enumerate() {
        met.compartment = if i == 0 { "e-x" } else { "c" }.into();
        met.charge = Some(-(i as i32));
        met.formula = (i == 1).then(|| "C6H12O6".into());
    }
    *m.compartments_mut() = vec![fluxome::Compartment { id: "c".into(), name: "cytosol & co".into() }];
    m.metabolites_mut()[0].annotation.insert("chebi".into(), vec!["CHEBI:4167".into(), "CHEBI:17634".into()]);
    m.metabolites_mut()[0].annotation.insert("sbo".into(), vec!["SBO:0000247".into(), "SBO:0000299".into()]);
    m.metabolites_mut()[1].annotation.insert("sbo".into(), vec!["not an sbo term".into()]);
    m.reactions_mut()[1].annotation.insert("sbo".into(), vec!["SBO:0000176".into()]);
    m.reactions_mut()[1].subsystem = "Glycolysis/Gluconeogenesis".into();
    m.reactions_mut()[2].subsystem = "Glycolysis/Gluconeogenesis".into();
    m.reactions_mut()[3].subsystem = "x & y".into();
    m.genes_mut()[0].name = "geneA".into();
    m.genes_mut()[1].annotation.insert("ncbigene".into(), vec!["945".into()]);
    m.constrain("cap-1", [("EX_glc(e)", 1.0), ("3pg", -0.25)], (f64::NEG_INFINITY, 5.0)).unwrap();
    m.constrain("2nd", [("R_dup", 1.0)], 1.0..=2.0).unwrap();

    let text = io::sbml::to_string(&m).unwrap();
    assert!(text.contains(r#"id="R_EX_glc__40__e__41__""#), "{text}");
    assert!(text.contains(r#"<compartment id="e__45__x" constant="true"/>"#), "{text}");
    assert!(!text.contains("my-model"));

    let back = round_trip(&m);
    // the compartment species refer to but the model doesn't list is added
    assert_eq!(back.compartments().len(), 2);
    assert_eq!(back.compartments()[1].id, "e-x");
    m.compartments_mut().push(fluxome::Compartment { id: "e-x".into(), name: String::new() });
    assert_same(&m, &back);

    let (a, b) = (m.fba().unwrap(), back.fba().unwrap());
    assert_eq!(a.objective, b.objective);
}

#[test]
fn write_picks_format_by_extension() {
    let m = ecoli("json");
    for ext in ["xml", "sbml", "json"] {
        let path = Temp::new(&format!("model.{ext}"));
        io::write(&m, &path.0).unwrap();
        let text = std::fs::read_to_string(&path.0).unwrap();
        assert_eq!(text.starts_with("<?xml"), ext != "json");
        assert_same(&m, &fluxome::read(&path.0).unwrap());
    }
    assert!(io::write(&m, &Temp::new("model.txt").0).is_err());
}

/// Skipped when xmllint isn't installed.
#[test]
fn xmllint_accepts_the_output() {
    if Command::new("xmllint").arg("--version").output().is_err() {
        eprintln!("xmllint not found; skipped");
        return;
    }
    let mut m = ecoli("json");
    m.constrain("pool", [("PGK", 1.0)], ..=3.0).unwrap();
    m.reactions_mut()[0].name = "<&>\"'\n".into();
    let path = Temp::new("lint.xml");
    io::write_sbml(&m, &path.0).unwrap();
    let out = Command::new("xmllint").arg("--noout").arg(&path.0).output().unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
}

#[test]
fn notes_round_trip() {
    // BiGG keeps original ids as list notes; cobrapy keeps notes in JSON and
    // SBML (#8)
    use fluxome::Note;
    let mut m = ecoli("json");
    let j = m.require_reaction("PGK").unwrap();
    assert_eq!(m.reactions()[j].notes["original_bigg_ids"], Note::List(vec!["PGK".into()]));
    m.reactions_mut()[j].notes.insert("Confidence Level".into(), Note::Text("4 & <sure>".into()));
    m.reactions_mut()[j].notes.insert("empty".into(), Note::List(vec![]));
    let back = round_trip(&m);
    assert_eq!(back.reactions()[j].notes, m.reactions()[j].notes);
    assert!(back.metabolites().iter().zip(m.metabolites()).all(|(a, b)| a.notes == b.notes && !a.notes.is_empty()));
    assert!(back.genes().iter().zip(m.genes()).all(|(a, b)| a.notes == b.notes && !a.notes.is_empty()));
    let json = io::json::parse(&io::json::to_string(&m).unwrap()).unwrap();
    assert_eq!(json.reactions()[j].notes, m.reactions()[j].notes);

    // cobrapy writes lists as Python reprs; Level 2 COBRA keys stay fields
    let text = io::sbml::to_string(&m)
        .unwrap()
        .replace("<p>original_bigg_ids: [\"PGK\"]</p>", "<p>original_bigg_ids: ['PGK', 'PGK_1']</p><p>SUBSYSTEM: Other</p>");
    let back = io::sbml::parse(&text).unwrap();
    let notes = &back.reactions()[j].notes;
    assert_eq!(notes["original_bigg_ids"], Note::List(vec!["PGK".into(), "PGK_1".into()]));
    assert!(!notes.contains_key("SUBSYSTEM"));
}

#[test]
fn gzipped_files_by_trailing_gz() {
    // BiGG serves .xml.gz; a trailing .gz is gzip around any format (#10)
    let m = ecoli("json");
    let z = m.fba().unwrap().objective;
    for name in ["m.xml.gz", "m.json.gz", "m.mat.gz", "m.SBML.GZ"] {
        let t = Temp::new(name);
        fluxome::write(&m, &t.0).unwrap();
        assert_eq!(std::fs::read(&t.0).unwrap()[..2], [0x1f, 0x8b], "{name} is gzipped");
        let back = fluxome::read(&t.0).unwrap();
        assert_eq!(back.reaction_ids().iter().collect::<Vec<_>>(), m.reaction_ids().iter().collect::<Vec<_>>(), "{name}");
        assert!((back.fba().unwrap().objective - z).abs() < 1e-9, "{name}");
    }
    let t = Temp::new("m.gz");
    assert!(fluxome::write(&m, &t.0).unwrap_err().to_string().contains("unknown model file type"));
}
