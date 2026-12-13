use fluxome::{Model, io};

#[test]
fn json_direction_is_explicit_only_for_minimization() {
    let mut m = io::json::parse(r#"{"reactions":[{"id":"x","objective_coefficient":1}]}"#).unwrap();
    assert!(m.maximize);
    assert!(!io::json::to_string(&m).unwrap().contains("objective_direction"));
    m.maximize = false;
    let text = io::json::to_string(&m).unwrap();
    assert!(!io::json::parse(&text).unwrap().maximize);
    assert!(io::json::parse(&text.replace("\"min\"", "\"sideways\"")).is_err());
}

#[test]
fn duplicate_map_keys_are_errors() {
    for field in [
        r#""compartments":{"x":"a","x":"b"},"reactions":[]"#,
        r#""reactions":[{"id":"r","metabolites":{"x":1,"\u0078":2}}]"#,
        r#""reactions":[{"id":"x"}],"constraints":[{"id":"q","reactions":{"x":1,"x":2}}]"#,
        r#""reactions":[{"id":"r","notes":{"x":"a","x":"b"}}]"#,
    ] {
        let error = io::json::parse(&format!("{{{field}}}")).unwrap_err().to_string();
        assert!(error.contains("duplicate") && error.contains('x'), "{error}");
    }
}

#[test]
fn invalid_charges_are_never_rounded_or_clipped() {
    for charge in ["0.5", "-1.5", "2147483648", "-2147483649"] {
        let json = format!(r#"{{"metabolites":[{{"id":"v","charge":{charge}}}],"reactions":[]}}"#);
        assert!(io::json::parse(&json).unwrap_err().to_string().contains("charge"));
        for species in [
            format!(r#"<species id="v" charge="{charge}"/>"#),
            format!(r#"<species id="v"><notes><p>CHARGE: {charge}</p></notes></species>"#),
        ] {
            let xml = format!(r#"<sbml><model>{species}<reaction id="r"/></model></sbml>"#);
            assert!(io::sbml::parse(&xml).unwrap_err().to_string().contains("charge"));
        }
    }
}

#[test]
fn mat_cell_ids_keep_significant_spaces() {
    let m = io::json::parse(r#"{"metabolites":[{"id":"v"}],"reactions":[{"id":"a"},{"id":" a"},{"id":"a "}]}"#).unwrap();
    let back = io::mat::parse(&io::mat::to_bytes(&m).unwrap()).unwrap();
    assert!(back.reaction_ids().iter().eq(["a", " a", "a "]));
}

#[test]
fn unsupported_shapes_leave_the_destination_intact() {
    let dir = tempfile::tempdir().unwrap();
    let no_mets = io::json::parse(r#"{"reactions":[{"id":"x"}]}"#).unwrap();
    for ext in ["xml", "xml.gz", "mat", "mat.gz"] {
        let path = dir.path().join(format!("existing.{ext}"));
        std::fs::write(&path, b"original").unwrap();
        assert!(io::write(&Model::default(), &path).is_err());
        if ext.starts_with("mat") {
            assert!(io::write(&no_mets, &path).is_err());
        }
        assert_eq!(std::fs::read(&path).unwrap(), b"original");
    }
}

#[test]
fn export_warnings_follow_the_destination_and_the_data() {
    let mut m = io::json::parse(
        r#"{
        "metabolites":[{"id":"x[c]","charge":-1.0},{"id":"y_c"}],
        "reactions":[{"id":"r","metabolites":{"x[c]":1}}],
        "constraints":[{"id":"q","reactions":{"r":1},"upper_bound":5}]
    }"#,
    )
    .unwrap();
    let json: serde_json::Value = serde_json::from_str(&io::json::to_string(&m).unwrap()).unwrap();
    assert_eq!(json["metabolites"][0]["charge"].as_i64(), Some(-1));
    let warnings = |m: &Model, path: &str| io::write_warnings(m, path).unwrap().join(" ");
    assert!(warnings(&m, "a.xml").is_empty());
    assert!(warnings(&m, "a.json.gz").contains("constraints"));
    let mat = warnings(&m, "a.MAT.gz");
    for risk in ["bracketed", "compartment", "coupling"] {
        assert!(mat.contains(risk), "{mat}");
    }
    m.maximize = false;
    assert!(warnings(&m, "a.sbml.gz").contains("empty objective"));
    m.set_objective([("r", 1.0)], false).unwrap();
    assert!(warnings(&m, "a.sbml.gz").is_empty());
}
