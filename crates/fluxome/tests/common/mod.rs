use fluxome::Model;

/// Compare every stored field after accounting for each format's term ordering.
pub fn assert_same(a: &Model, b: &Model, ext: &str) {
    let format = ext.trim_end_matches(".gz");
    assert_eq!((&a.id, &a.name, a.maximize), (&b.id, &b.name, b.maximize), "{ext}");
    assert_eq!(a.annotation, b.annotation, "{ext}");
    assert_eq!(a.notes, b.notes, "{ext}");
    assert_eq!(a.compartments(), b.compartments(), "{ext}");
    assert_eq!(a.metabolites(), b.metabolites(), "{ext}");
    assert_eq!(a.genes(), b.genes(), "{ext}");
    assert_eq!(a.num_reactions(), b.num_reactions(), "{ext}");
    for (j, (x, y)) in a.reactions().iter().zip(b.reactions()).enumerate() {
        let (mut x, mut y) = (x.clone(), y.clone());
        if format != "json" {
            x.metabolites.sort_by_key(|t| t.0);
            y.metabolites.sort_by_key(|t| t.0);
        }
        if format == "mat" {
            assert_eq!(a.gene_rule(j), b.gene_rule(j), "{ext} {}", x.id);
            (x.gpr, y.gpr) = (None, None);
        }
        assert_eq!(x, y, "{ext} {}", x.id);
    }
    let constraints = |m: &Model| {
        let mut cs = m.constraints().to_vec();
        if format == "mat" {
            for c in &mut cs {
                c.reactions.sort_by_key(|t| t.0);
            }
        }
        cs
    };
    assert_eq!(constraints(a), constraints(b), "{ext}");
}
