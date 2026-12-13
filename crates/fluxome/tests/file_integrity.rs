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

fn example() -> Model {
    io::json::parse(
        r#"{
        "id":"fixture","compartments":{"c":"cell"},
        "metabolites":[{"id":"x","compartment":"c"}],
        "reactions":[{"id":"r","metabolites":{"x":1},"objective_coefficient":1}],
        "constraints":[{"id":"q","reactions":{"r":1},"upper_bound":2}]
    }"#,
    )
    .unwrap()
}

#[test]
fn failed_edits_preserve_data_and_indexes() {
    let mut m = example();
    let before = io::json::to_string(&m).unwrap();
    type Edit = fn(&mut Model) -> Result<(), fluxome::Error>;
    let edits: &[Edit] = &[
        |m| m.set_bounds("r", (2., 1.)),
        |m| m.set_objective([("r", 2.), ("missing", 3.)], false),
        |m| m.set_objective([("r", f64::NAN)], false),
        |m| m.set_gene_rule("r", "new and ("),
        |m| m.remove_reactions(["r", "missing"]),
        |m| m.remove_constraints(["q", "missing"]),
        |m| m.add_reaction(m.reactions()[0].clone()).map(|_| ()),
    ];
    for edit in edits {
        assert!(edit(&mut m).is_err());
        assert_eq!(io::json::to_string(&m).unwrap(), before);
        assert_eq!(m.reaction_index("r"), Some(0));
        assert_eq!(m.constraint_index("q"), Some(0));
        assert_eq!(m.gene_index("new"), None);
    }
}

#[test]
fn extreme_bounds_and_repeatable_exports() {
    let dir = tempfile::tempdir().unwrap();
    let mut m = example();
    for x in [0., f64::from_bits(1), f64::MIN_POSITIVE, 0.1, f64::from_bits(1.0f64.to_bits() + 1), f64::MAX, f64::INFINITY] {
        m.set_bounds("r", (-x, x)).unwrap();
        for ext in ["json", "xml", "mat", "json.gz", "xml.gz", "mat.gz"] {
            let p = dir.path().join(format!("m.{ext}"));
            io::write(&m, &p).unwrap();
            let bytes = std::fs::read(&p).unwrap();
            io::write(&m, &p).unwrap();
            assert_eq!(bytes, std::fs::read(&p).unwrap(), "{ext}");
            let back = io::read(&p).unwrap();
            let r = &back.reactions()[0];
            assert_eq!((r.lower_bound, r.upper_bound), (-x, x), "{ext}");
            if ext.ends_with(".gz") {
                assert!(io::read_bytes(&p.to_string_lossy(), &bytes[..bytes.len() - 1]).is_err());
            }
        }
    }
}

#[test]
fn damaged_mat_streams_are_errors() {
    let mut data = io::mat::to_bytes(&example()).unwrap();
    *data.last_mut().unwrap() ^= 1;
    assert!(io::mat::parse(&data).is_err(), "bad checksum");
    data.truncate(data.len() - 4);
    let n = (data.len() - 136) as u32;
    data[132..136].copy_from_slice(&n.to_le_bytes());
    assert!(io::mat::parse(&data).is_err(), "missing checksum");
}

#[test]
fn xml_booleans_use_both_lexical_forms() {
    let parse = |flag: &str| {
        io::sbml::parse(&format!(
            r#"<sbml><model><species id="x" boundaryCondition="1"/><reaction id="r" reversible="{flag}"/></model></sbml>"#
        ))
    };
    let m = parse("0").unwrap();
    assert_eq!(m.reactions()[0].lower_bound, 0.);
    assert_eq!(m.num_metabolites(), 0);
    assert!(parse("maybe").is_err());
}

#[test]
fn malformed_documents_are_rejected() {
    let xml = io::sbml::to_string(&example()).unwrap();
    for text in [xml.repeat(2), format!("{xml}garbage"), "<other><reaction id=\"x\"/></other>".to_string(), "<sbml>".repeat(257)]
    {
        assert!(io::sbml::parse(&text).is_err());
    }
    let json = io::json::to_string(&example()).unwrap();
    assert!(io::json::parse(&json.repeat(2)).is_err());
    for (name, data) in [("m.json", json.as_bytes()), ("m.xml", xml.as_bytes())] {
        assert!(io::read_bytes(name, &data[..data.len() / 2]).is_err());
    }
}

#[test]
fn unsupported_sbml_content_warns_once_per_category() {
    let xml = r#"<sbml><model><notes><p>source</p></notes><annotation><info/></annotation>
        <reaction id="r"><kineticLaw><math><cn>1</cn></math></kineticLaw></reaction>
        <reaction id="s"><kineticLaw><math><cn>2</cn></math></kineticLaw></reaction>
    </model></sbml>"#;
    let read = io::sbml::parse_with(xml, &Default::default()).unwrap();
    assert_eq!(read.warnings.len(), 2);
    assert!(read.warnings.iter().any(|s| s.contains("equations")));
    assert!(read.warnings.iter().any(|s| s.contains("model-level")));
}

#[test]
fn model_metadata_survives_json_and_sbml() {
    let text = r#"{"id":"demo","annotation":{"sbo":"SBO:0000001","doi":"10.123/a","custom":["A","B"]},
        "notes":{"source":"a & b","ids":["a","b"]},"reactions":[{"id":"r","notes":{"source":"other"}}]}"#;
    let m = io::json::parse(text).unwrap();
    let xml = io::sbml::to_string(&m).unwrap();
    let read = io::sbml::parse_with(&xml, &Default::default()).unwrap();
    assert!(read.warnings.is_empty(), "{:?}", read.warnings);
    let result: serde_json::Value = serde_json::from_str(&io::json::to_string(&read.model).unwrap()).unwrap();
    let expected: serde_json::Value = serde_json::from_str(text).unwrap();
    assert_eq!(result["annotation"], expected["annotation"]);
    assert_eq!(result["notes"], expected["notes"]);
    assert_eq!(result["reactions"][0]["notes"]["source"], "other");
}

#[test]
fn cleanup_keeps_chained_collisions_and_their_references_distinct() {
    let xml = r#"<sbml><model>
        <compartment id="a"/><compartment id="__97__"/>
        <species id="M_x" compartment="a"/><species id="x" compartment="__97__"/><species id="M_M_x"/>
        <reaction id="R_R_y"><listOfProducts><speciesReference species="M_M_x"/></listOfProducts></reaction>
        <reaction id="R_y"/><reaction id="y"/><reaction id="R_keep"/>
    </model></sbml>"#;
    let m = io::sbml::parse(xml).unwrap();
    assert_eq!(m.reaction_index("R_R_y"), Some(0));
    assert_eq!(m.reaction_index("R_y"), Some(1));
    assert_eq!(m.reaction_index("y"), Some(2));
    assert_eq!(m.reaction_index("keep"), Some(3));
    assert_eq!(m.metabolites()[1].compartment, "__97__");
    assert_eq!(m.compartments()[1].id, "__97__");
    assert_eq!(m.metabolite_index("M_M_x"), Some(m.reactions()[0].metabolites[0].0));
}

#[test]
fn only_standard_model_references_belong_to_the_model() {
    let xml = r##"<sbml><model metaid="top"><annotation>
        <extension><reaction id="phantom"/><rdf:RDF><rdf:Description rdf:about="#top"><rdf:li rdf:resource="https://identifiers.org/x/private"/></rdf:Description></rdf:RDF></extension>
        <rdf:RDF><rdf:Description rdf:about="#top"><bqbiol:is><rdf:Bag>
        <rdf:li rdf:resource="https://identifiers.org/doi:10.123/foo"/>
        </rdf:Bag></bqbiol:is></rdf:Description>
        <rdf:Description rdf:about="#else"><rdf:li rdf:resource="https://identifiers.org/x/unrelated"/></rdf:Description></rdf:RDF>
    </annotation><reaction id="r"/></model></sbml>"##;
    let m = io::sbml::parse(xml).unwrap();
    assert_eq!(m.num_reactions(), 1);
    assert_eq!(m.annotation.len(), 1);
    assert_eq!(m.annotation["doi"], ["10.123/foo"]);
}

#[test]
fn coefficient_overflow_leaves_indexes_unchanged() {
    let mut m = example();
    let terms = vec![(0, f64::MAX), (0, f64::MAX)];
    let r = fluxome::Reaction { id: "too_big".into(), metabolites: terms.clone(), ..Default::default() };
    let c = fluxome::Constraint { id: "too_big".into(), reactions: terms, ..Default::default() };
    assert!(m.add_reaction(r).is_err());
    assert!(m.add_constraint(c).is_err());
    assert_eq!(m.reaction_index("too_big"), None);
    assert_eq!(m.constraint_index("too_big"), None);
}

#[test]
fn unprefixed_ids_cannot_shadow_generated_ids() {
    let mut m = example();
    m.id = "R_r".into();
    m.compartments_mut()[0].id = "M_x".into();
    m.metabolites_mut()[0].compartment = "M_x".into();
    let xml = io::sbml::to_string(&m).unwrap();
    assert_eq!(xml.matches(" id=\"R_r\"").count(), 1);
    assert_eq!(xml.matches(" id=\"M_x\"").count(), 1);
    let back = io::sbml::parse(&xml).unwrap();
    assert_eq!(back.id, m.id);
    assert_eq!(back.compartments(), m.compartments());
    assert_eq!(back.metabolites(), m.metabolites());
}

#[test]
fn separate_sbml_scopes_are_never_combined() {
    let xml = r#"<sbml xmlns:comp="http://www.sbml.org/sbml/level3/version1/comp/version1">
        <model><reaction id="one"/><comp:listOfSubmodels>
        <comp:submodel comp:id="sub" comp:modelRef="other"/></comp:listOfSubmodels></model>
        <comp:listOfModelDefinitions><comp:modelDefinition id="other"><reaction id="two"/>
        </comp:modelDefinition></comp:listOfModelDefinitions></sbml>"#;
    assert!(io::sbml::parse(xml).unwrap_err().to_string().contains("submodels"));
}
