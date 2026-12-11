//! COBRA Toolbox MAT-files. Fixtures in tests/data:
//! - `e_coli_core.mat`: cobrapy 0.32 `create_mat_dict` of e_coli_core.json,
//!   saved compressed with scipy's `savemat`;
//! - `e_coli_core.bigg.mat`: BiGG's download (uncompressed, dense `S`, no
//!   compartment fields);
//! - `coupled.mat`: a toy in COBRA Toolbox style (`atp[c]` ids, `rules`,
//!   `osenseStr`, nested `subSystems`, coupling constraints), saved with
//!   scipy's `savemat`.

use std::path::{Path, PathBuf};

use fluxome::io::mat::{self, MatOptions};
use fluxome::{Annotation, Model, Reaction, io};

const GROWTH: f64 = 0.8739215069684307;

fn data(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(name)
}

fn read_mat(name: &str) -> (Model, Vec<String>) {
    let read = mat::parse_with(&std::fs::read(data(name)).unwrap(), &MatOptions::default()).unwrap();
    (read.model, read.warnings)
}

fn json() -> Model {
    fluxome::read(data("e_coli_core.json")).unwrap()
}

/// The annotation namespaces that have a COBRA Toolbox field.
fn mat_annotation(a: &Annotation) -> Annotation {
    const KNOWN: &[&str] = &[
        "hmdb",
        "inchi",
        "inchikey",
        "kegg.compound",
        "kegg.glycan",
        "kegg.drug",
        "pubchem.compound",
        "chebi",
        "metanetx.chemical",
        "seed.compound",
        "bigg.metabolite",
        "biocyc",
        "envipath",
        "lipidmaps",
        "reactome",
        "sabiork.compound",
        "slm",
        "sbo",
        "ec-code",
        "kegg.reaction",
        "metanetx.reaction",
        "seed.reaction",
        "bigg.reaction",
        "rhea",
        "sabiork.reaction",
        "ncbigene",
        "refseq",
        "uniprot",
        "ecogene",
        "asap",
    ];
    a.iter().filter(|(k, _)| KNOWN.contains(&k.as_str())).map(|(k, v)| (k.clone(), v.clone())).collect()
}

/// Everything equal, comparing stoichiometry by metabolite and only
/// annotations that MAT-files have fields for; they have no notes.
fn assert_same(a: &Model, b: &Model) {
    assert_eq!((&a.id, &a.name, a.maximize), (&b.id, &b.name, b.maximize));
    assert_eq!(a.compartments(), b.compartments());
    assert_eq!(a.num_metabolites(), b.num_metabolites());
    for (x, y) in a.metabolites().iter().zip(b.metabolites()) {
        let mut x = x.clone();
        x.annotation = mat_annotation(&x.annotation);
        x.notes.clear();
        assert_eq!(&x, y, "{}", x.id);
    }
    assert_eq!(a.num_genes(), b.num_genes());
    for (x, y) in a.genes().iter().zip(b.genes()) {
        // genes have no SBO field
        let mut annotation = mat_annotation(&x.annotation);
        annotation.remove("sbo");
        assert_eq!((&x.id, &x.name, &annotation), (&y.id, &y.name, &y.annotation));
    }
    let sorted = |r: &Reaction| {
        let mut r = r.clone();
        r.metabolites.sort_by_key(|&(i, _)| i);
        r.annotation = mat_annotation(&r.annotation);
        r.notes.clear();
        r
    };
    assert_eq!(a.num_reactions(), b.num_reactions());
    for (j, (x, y)) in a.reactions().iter().zip(b.reactions()).enumerate() {
        let (mut x, mut y) = (sorted(x), sorted(y));
        assert_eq!(a.gene_rule(j), b.gene_rule(j), "{}", x.id);
        (x.gpr, y.gpr) = (None, None);
        y.annotation = mat_annotation(&y.annotation);
        assert_eq!(x, y);
    }
    let constraints = |m: &Model| {
        let mut cs = m.constraints().to_vec();
        for c in &mut cs {
            c.reactions.sort_by_key(|&(j, _)| j);
        }
        cs
    };
    assert_eq!(constraints(a), constraints(b));
}

#[test]
fn reads_cobrapy_ecoli_like_json() {
    let (mut m, warnings) = read_mat("e_coli_core.mat");
    assert!(warnings.is_empty(), "{warnings:?}");
    let j = json();
    // cobrapy lists compartments in order of use
    m.compartments_mut().reverse();
    assert_same(&j, &m);
    assert!(m.reactions().iter().any(|r| !r.subsystem.is_empty()));
    let glc = &m.metabolites()[m.require_metabolite("glc__D_e").unwrap()];
    assert_eq!(glc.annotation["chebi"][..2], ["CHEBI:12965".to_string(), "CHEBI:20999".into()]);
    assert!((m.fba().unwrap().objective - GROWTH).abs() < 1e-9);
}

#[test]
fn reads_bigg_download() {
    // BiGG's file: uncompressed, dense S, metCharge, compartments from ids
    let (m, warnings) = read_mat("e_coli_core.bigg.mat");
    assert!(warnings.is_empty(), "{warnings:?}");
    let j = json();
    assert_eq!(m.id, "e_coli_core");
    assert_eq!(m.num_reactions(), 95);
    assert_eq!(m.num_metabolites(), 72);
    assert_eq!(m.num_genes(), 137);
    let ids = |m: &Model| m.compartments().iter().map(|c| c.id.clone()).collect::<Vec<_>>();
    assert_eq!(ids(&m), ["e", "c"]);
    for (a, b) in j.reactions().iter().zip(m.reactions()) {
        assert_eq!(a.id, b.id);
        assert_eq!(
            (a.lower_bound, a.upper_bound, a.objective_coefficient),
            (b.lower_bound, b.upper_bound, b.objective_coefficient)
        );
        let named = |m: &Model, r: &Reaction| {
            let mut v: Vec<(String, f64)> = r.metabolites.iter().map(|&(i, c)| (m.metabolites()[i].id.clone(), c)).collect();
            v.sort_by(|x, y| x.0.cmp(&y.0));
            v
        };
        assert_eq!(named(&j, a), named(&m, b), "{}", a.id);
        assert_eq!(a.subsystem, b.subsystem);
    }
    for (a, b) in j.metabolites().iter().zip(m.metabolites()) {
        assert_eq!((&a.id, &a.compartment, &a.formula, a.charge), (&b.id, &b.compartment, &b.formula, b.charge));
    }
    assert!((m.fba().unwrap().objective - GROWTH).abs() < 1e-9);
}

#[test]
fn round_trip() {
    let mut m = json();
    m.name = "E. coli core — ünïcode".into();
    m.maximize = false;
    m.reactions_mut()[0].objective_coefficient = 0.5;
    m.metabolites_mut()[3].charge = None;
    m.metabolites_mut()[4].formula = None;
    m.reactions_mut()[5].upper_bound = f64::INFINITY;
    m.constrain("pool", [("PGK", -1.0), ("PYK", 0.5)], ..=12.0).unwrap();
    m.constrain("ratio", [("PFK", 1.0), ("FBP", -2.0)], (-1.5, 1e-9)).unwrap();
    m.constrain("fixed", [("PFK", 1.0)], 3.0).unwrap();
    m.constrain("floor", [("PYK", 1.0)], 1.0..).unwrap();
    m.constraints_mut()[1].name = "a ratio".into();
    for bytes in [mat::to_bytes(&m).unwrap(), mat::to_bytes_uncompressed(&m).unwrap()] {
        let read = mat::parse_with(&bytes, &MatOptions::default()).unwrap();
        assert!(read.warnings.is_empty(), "{:?}", read.warnings);
        assert_same(&m, &read.model);
    }
    assert!(mat::to_bytes(&m).unwrap().len() < mat::to_bytes_uncompressed(&m).unwrap().len() / 4);
}

#[test]
fn write_and_read_by_extension() {
    let path = std::env::temp_dir().join(format!("fluxome-{}-e_coli_core.mat", std::process::id()));
    let m = json();
    io::write(&m, &path).unwrap();
    let back = fluxome::read(&path);
    std::fs::remove_file(&path).unwrap();
    let back = back.unwrap();
    assert_same(&m, &back);
    assert!((back.fba().unwrap().objective - GROWTH).abs() < 1e-9);
}

#[test]
fn coupling_constraints_and_toolbox_fields() {
    let (m, warnings) = read_mat("coupled.mat");
    assert!(warnings.is_empty(), "{warnings:?}");
    assert_eq!((m.id.as_str(), m.name.as_str()), ("toy", "A coupled toy"));
    let ids: Vec<&str> = m.metabolites().iter().map(|x| x.id.as_str()).collect();
    assert_eq!(ids, ["a_e", "b_c", "c_c"]);
    let comps: Vec<(&str, &str)> = m.compartments().iter().map(|c| (c.id.as_str(), c.name.as_str())).collect();
    assert_eq!(comps, [("e", "extracellular"), ("c", "cytosol")]);
    let a = &m.metabolites()[0];
    assert_eq!((a.compartment.as_str(), a.formula.as_deref(), a.charge), ("e", Some("C6H12O6"), Some(0)));
    assert_eq!(a.annotation["chebi"], ["CHEBI:4167"]);
    assert_eq!(a.annotation["kegg.compound"], ["C00031"]);
    assert_eq!((m.metabolites()[1].formula.as_deref(), m.metabolites()[1].charge), (None, None));
    assert_eq!(m.metabolites()[2].annotation["chebi"], ["CHEBI:16651"]);
    assert_eq!(m.reactions()[1].annotation["ec-code"], ["1.1.1.1", "2.2.2.2"]);
    assert_eq!(m.gene_rule(1), "g1 or g2");
    assert_eq!(m.gene_rule(2), "g2 and g3");
    let subsystems: Vec<&str> = m.reactions().iter().map(|r| r.subsystem.as_str()).collect();
    assert_eq!(subsystems, ["", "Up", "Up", "", ""]);
    assert_eq!(m.reactions()[2].upper_bound, f64::INFINITY);

    assert_eq!(m.constraints().len(), 2);
    let ratio = &m.constraints()[0];
    assert_eq!((ratio.id.as_str(), ratio.name.as_str()), ("ratio", "R1 = 2 R2"));
    assert_eq!(ratio.reactions, [(1, 1.0), (2, -2.0)]);
    assert_eq!((ratio.lower_bound, ratio.upper_bound), (0.0, 0.0));
    let cap = &m.constraints()[1];
    assert_eq!((cap.lower_bound, cap.upper_bound), (f64::NEG_INFINITY, 8.0));

    // max EX_b: R1 = 2 R2 and EX_b + EX_c = R1 + 2 R2 <= 8 give R1 = 4;
    // without them, all 10 units of a go to b
    assert!((m.fba().unwrap().objective - 4.0).abs() < 1e-9);
    let mut free = m.clone();
    for c in free.constraints_mut().iter_mut() {
        (c.lower_bound, c.upper_bound) = (f64::NEG_INFINITY, f64::INFINITY);
    }
    assert!((free.fba().unwrap().objective - 10.0).abs() < 1e-9);

    // and the same after a round trip
    let back = mat::parse(&mat::to_bytes(&m).unwrap()).unwrap();
    assert_same(&m, &back);

    // ids as written
    let kept = mat::parse_with(
        &std::fs::read(data("coupled.mat")).unwrap(),
        &MatOptions { rewrite_met_ids: false, ..Default::default() },
    )
    .unwrap()
    .model;
    assert_eq!(kept.metabolites()[0].id, "a[e]");
}

#[test]
fn picks_the_variable() {
    let bytes = std::fs::read(data("coupled.mat")).unwrap();
    let options = MatOptions { variable: Some("model".into()), ..Default::default() };
    assert_eq!(mat::parse_with(&bytes, &options).unwrap().model.id, "toy");
    let options = MatOptions { variable: Some("other".into()), ..Default::default() };
    assert!(mat::parse_with(&bytes, &options).unwrap_err().to_string().contains("no variable other"));
}
