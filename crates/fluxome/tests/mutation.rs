use fluxome::gpr::Gpr;
use fluxome::{Model, io};

fn fixture() -> Model {
    let mut m = Model::new("example");
    m.reaction("first", "a -> b").unwrap();
    m.reaction("second", "b -> c").unwrap();
    m.set_gene_rule("first", "x and (y or z)").unwrap();
    m.constrain("link", [("first", 2.0)], ..=1.).unwrap();
    m
}

#[test]
fn references_follow_reordered_objects() {
    let mut m = fixture();
    let before = m.equation("first").unwrap();
    m.metabolites_mut().reverse();
    m.genes_mut().rotate_left(1);
    m.reactions_mut().swap(0, 1);
    assert_eq!(m.equation("first").unwrap(), before);
    assert_eq!(m.gene_rule(1), "x and (y or z)");
    assert_eq!(m.constraints()[0].reactions, [(1, 2.)]);
}

#[test]
fn invalid_edits_cannot_replace_files() {
    let dir = tempfile::tempdir().unwrap();
    type Edit = fn(&mut Model);
    let edits: &[Edit] = &[
        |m| m.reactions_mut()[0].metabolites.push((0, 1.)),
        |m| m.reactions_mut()[0].gpr = Some(Gpr::Gene(99)),
        |m| m.reactions_mut()[0].objective_coefficient = f64::NAN,
        |m| m.constraints_mut()[0].reactions.push((0, 2.)),
        |m| m.constraints_mut()[0].reactions[0].0 = 99,
        |m| m.reactions_mut()[0].lower_bound = 1e10,
        |m| m.reactions_mut()[0].metabolites[0].1 = 0.,
        |m| m.reactions_mut()[0].gpr = Some(Gpr::And(vec![])),
        |m| m.compartments_mut().resize(2, fluxome::Compartment::default()),
        |m| {
            let mut rows = m.reactions_mut();
            rows[0].id = "second".into();
            std::mem::forget(rows);
        },
    ];
    for edit in edits {
        let mut m = fixture();
        edit(&mut m);
        assert!(m.validate().is_err());
        assert!(m.fba().is_err());
        assert!(m.check().flux(false).run().is_err());
        for ext in ["json", "xml", "mat", "json.gz", "xml.gz", "mat.gz"] {
            let path = dir.path().join(format!("out.{ext}"));
            std::fs::write(&path, b"original").unwrap();
            assert!(io::write(&m, &path).is_err(), "{ext}");
            assert_eq!(std::fs::read(path).unwrap(), b"original");
        }
    }
}

#[test]
fn failed_equation_does_not_leave_new_items() {
    let mut m = fixture();
    let before = io::json::to_string(&m).unwrap();
    assert!(m.reaction("bad", "1e308 fresh[new] + 1e308 fresh_new -> a").is_err());
    assert_eq!(m.metabolite_index("fresh_new"), None);
    assert_eq!(io::json::to_string(&m).unwrap(), before);
}

#[test]
fn reordering_and_renaming_in_separate_edits_preserves_links() {
    let mut m = fixture();
    m.reactions_mut().reverse();
    m.reactions_mut()[1].id = "renamed".into();
    m.genes_mut().reverse();
    m.genes_mut()[2].id = "new".into();
    let copy = io::json::parse(&io::json::to_string(&m).unwrap()).unwrap();
    let i = copy.require_reaction("renamed").unwrap();
    assert_eq!(copy.constraints()[0].reactions, [(i, 2.)]);
    assert_eq!(copy.gene_rule(i), "new and (y or z)");
}

#[test]
fn invalid_reference_cannot_interrupt_removal_halfway() {
    let mut m = fixture();
    m.constraints_mut()[0].reactions[0].0 = 99;
    assert!(m.remove_reactions(["first"]).is_err());
    assert_eq!(m.reaction_index("first"), Some(0));
    assert_eq!(m.num_reactions(), 2);
}

#[test]
fn checked_edits_preserve_links_across_round_trips() {
    let mut m = fixture();
    m.constrain("other", [("second", 3.)], ..=2.).unwrap();
    m.reorder_reactions(["second", "first"]).unwrap();
    m.reorder_metabolites([2, 0, 1]).unwrap();
    m.reorder_genes(["y", "z", "x"]).unwrap();
    m.reorder_constraints([1, 0]).unwrap();
    m.rename_reaction("first", "renamed").unwrap();
    m.rename_gene(2, "new").unwrap();
    m.rename_metabolite("a", "start").unwrap();
    m.rename_constraint("link", "cap").unwrap();
    m.rename_constraint("cap", "cap").unwrap();

    let copy = io::json::parse(&io::json::to_string(&m).unwrap()).unwrap();
    for model in [&m, &copy] {
        model.validate().unwrap();
        assert_eq!(model.reaction_index("first"), None);
        assert_eq!(model.reaction_index("renamed"), Some(1));
        assert_eq!(model.constraint_index("cap"), Some(1));
        assert_eq!(model.constraints()[1].reactions, [(1, 2.)]);
        assert_eq!(model.constraints()[0].reactions, [(0, 3.)]);
        assert_eq!(model.gene_rule(1), "new and (y or z)");
        assert_eq!(model.equation(1).unwrap(), "start -> b");
    }
}

#[test]
fn rejected_edits_leave_items_indexes_and_links_unchanged() {
    let mut m = fixture();
    let before = io::json::to_string(&m).unwrap();
    type Edit = fn(&mut Model) -> Result<(), fluxome::Error>;
    let edits: &[Edit] = &[
        |m| m.rename_reaction("first", "second"),
        |m| m.rename_gene("absent", "new"),
        |m| m.rename_metabolite(3, "new"),
        |m| m.rename_constraint(1, "new"),
        |m| m.reorder_reactions(["second", "second"]),
        |m| m.reorder_metabolites(["b", "c"]),
        |m| m.reorder_genes([1, 0, 3]),
        |m| m.reorder_constraints(["link", "absent"]),
    ];
    for edit in edits {
        assert!(edit(&mut m).is_err());
        m.validate().unwrap();
        assert_eq!(io::json::to_string(&m).unwrap(), before);
    }
}
