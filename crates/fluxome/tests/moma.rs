//! Linear MOMA and ROOM on e_coli_core; MOMA reference values are cobrapy's
//! (`moma(model, solution=pfba(model), linear=True)`).

use std::path::Path;

use fluxome::Model;

fn ecoli() -> Model {
    fluxome::read(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/e_coli_core.json")).unwrap()
}

fn distance(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| (x - y).abs()).sum()
}

#[test]
fn linear_moma_matches_cobrapy() {
    let model = ecoli();
    let wt = model.pfba().run().unwrap();
    for (gene, growth, dist) in
        [("b4025", 0.8425697466822636, 70.96499763492464), ("b0767", 0.8321671165963798, 71.06716241335685)]
    {
        let sol = model.without_genes([gene]).unwrap().moma(&wt).run().unwrap();
        assert!((sol.objective - growth).abs() < 1e-6, "{gene}: growth {}", sol.objective);
        assert!((distance(&sol.fluxes, &wt.fluxes) - dist).abs() < 1e-5, "{gene}");
    }
    // a gene without flux in the reference changes nothing
    let sol = model.without_genes(["b2914"]).unwrap().moma(&wt).run().unwrap();
    assert!(distance(&sol.fluxes, &wt.fluxes) < 1e-9);
}

#[test]
fn room_keeps_most_fluxes() {
    let model = ecoli();
    let wt = model.pfba().run().unwrap();
    let mutant = model.without_genes(["b4025"]).unwrap();
    let room = mutant.room(&wt).run().unwrap();
    let n = model.num_reactions();
    // the changed fluxes are the integer indicators that are 1
    let changed: Vec<&str> = (0..n).filter(|&j| room.values[n + j] > 0.5).map(|j| model.reactions()[j].id.as_str()).collect();
    for j in (0..n).filter(|&j| room.values[n + j] < 0.5) {
        let w = wt.fluxes[j];
        assert!((room.fluxes[j] - w).abs() <= 0.03 * w.abs() + 0.001 + 1e-6, "{} moved", model.reactions()[j].id);
    }
    assert!(changed.contains(&"PGI"), "{changed:?}");
    assert!(room.objective > 0.8, "{}", room.objective);
    // the relaxation changes fewer fluxes "fractionally"
    let relaxed = mutant.room(&wt).linear().run().unwrap();
    let total: f64 = relaxed.values[n..].iter().sum();
    assert!(total <= changed.len() as f64 + 1e-6);
}

#[test]
fn deletion_scans_with_moma() {
    let model = ecoli();
    let scan = model.deletions().only(["b4025", "b0767", "b2914"]).moma().run().unwrap();
    let growth = |g: &str| scan.get(g).unwrap().objective.unwrap();
    assert!((growth("b4025") - 0.8425697466822636).abs() < 1e-6);
    assert!((growth("b0767") - 0.8321671165963798).abs() < 1e-6);
    assert!((growth("b2914") - scan.wild_type).abs() < 1e-9);
    let room = model.deletions().only(["b4025"]).room().run().unwrap();
    assert!(room.get("b4025").unwrap().objective.unwrap() > 0.8);
}
