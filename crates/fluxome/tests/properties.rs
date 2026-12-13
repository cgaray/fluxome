//! Properties that hold for every model, checked on random small networks:
//! file round trips, optimality, and the relations between analyses (FVA
//! contains the optimum, deletions never help, pFBA keeps the optimum with
//! no more flux). The fixed examples elsewhere check the numbers; these
//! check the rules on networks nobody wrote by hand.

use fluxome::{Model, Solution, io};
use proptest::prelude::*;

const TOL: f64 = 1e-6;

/// A random reaction: `(substrates, products)` as (metabolite, coefficient),
/// bounds, and a gene rule over g0..g3 (empty for none).
#[derive(Debug, Clone)]
struct Rxn {
    left: Vec<(usize, u8)>,
    right: Vec<(usize, u8)>,
    bounds: (f64, f64),
    rule: String,
}

/// Mostly bounds that allow zero flux, sometimes a forced flux (a fixed
/// value, or a positive lower bound like a maintenance reaction's).
fn bounds() -> impl Strategy<Value = (f64, f64)> {
    prop_oneof![
        4 => Just((0.0, 1000.0)),
        4 => Just((-1000.0, 1000.0)),
        4 => Just((-10.0, 0.0)),
        4 => Just((0.0, 10.0)),
        4 => (-10.0..0.0f64, 0.0..100.0f64),
        1 => Just((2.0, 2.0)),
        1 => (0.5..10.0f64, 10.0..100.0f64),
    ]
}

fn rule() -> impl Strategy<Value = String> {
    let gene = (0..4u8).prop_map(|g| format!("g{g}"));
    let leaf = prop_oneof![Just(String::new()), gene];
    leaf.prop_recursive(2, 6, 3, |inner| {
        (prop::collection::vec(inner, 2..4), any::<bool>()).prop_map(|(xs, and)| {
            let xs: Vec<String> = xs.into_iter().filter(|x| !x.is_empty()).collect();
            match xs.len() {
                0 => String::new(),
                1 => xs[0].clone(),
                _ => format!("({})", xs.join(if and { " and " } else { " or " })),
            }
        })
    })
}

fn reaction(metabolites: usize) -> impl Strategy<Value = Rxn> {
    let side = prop::collection::vec((0..metabolites, 1..4u8), 0..3);
    (side.clone(), side, bounds(), rule()).prop_map(|(left, right, bounds, rule)| Rxn { left, right, bounds, rule })
}

/// A model of 2..6 metabolites and 2..9 reactions, maximizing one of them.
/// Every metabolite has an exchange, so most models have a feasible flux.
fn model() -> impl Strategy<Value = Model> {
    (2..6usize)
        .prop_flat_map(|m| {
            (Just(m), prop::collection::vec(reaction(m), 2..9), prop::collection::vec(bounds(), m), any::<prop::sample::Index>())
        })
        .prop_map(|(m, reactions, exchanges, objective)| {
            let mut model = Model::new("random");
            let side = |terms: &[(usize, u8)]| {
                // merge repeats: the equation parser would add them anyway
                let mut merged: Vec<(usize, u8)> = Vec::new();
                for &(i, c) in terms {
                    match merged.iter_mut().find(|t| t.0 == i) {
                        Some(t) => t.1 += c,
                        None => merged.push((i, c)),
                    }
                }
                merged.iter().map(|(i, c)| format!("{c} m{i}_c")).collect::<Vec<_>>().join(" + ")
            };
            for (k, r) in reactions.iter().enumerate() {
                let rule = r.rule.clone();
                let equation = format!("{} <=> {}", side(&r.left), side(&r.right));
                let built = model.reaction(&format!("R{k}"), &equation).unwrap().bounds(r.bounds);
                built.rule(&rule).unwrap();
            }
            for (i, b) in exchanges.iter().enumerate() {
                model.reaction(&format!("EX_m{i}_c"), &format!("m{i}_c <=> ")).unwrap().bounds(*b);
            }
            let _ = m;
            let objective = objective.index(reactions.len());
            model.maximize(format!("R{objective}").as_str()).unwrap();
            model
        })
}

/// Checks that `sol` is a flux of `model` (mass balance and bounds), and
/// that its duals prove it optimal: each reduced cost is `c - Sᵀy`, with the
/// sign its bounds allow.
fn assert_optimal(model: &Model, sol: &Solution) {
    let mut balance = vec![0.0; model.num_metabolites()];
    let mut sty = vec![0.0; model.num_reactions()];
    for (j, r) in model.reactions().iter().enumerate() {
        let v = sol[j];
        assert!(v >= r.lower_bound - TOL && v <= r.upper_bound + TOL, "{} = {v} outside its bounds", r.id);
        for &(i, a) in &r.metabolites {
            balance[i] += a * v;
            sty[j] += a * sol.shadow_price(i).unwrap();
        }
    }
    for (i, b) in balance.iter().enumerate() {
        assert!(b.abs() < TOL, "{} is out of balance by {b}", model.metabolites()[i].id);
    }
    for (j, r) in model.reactions().iter().enumerate() {
        let d = sol.reduced_cost(j).unwrap();
        assert!((d - (r.objective_coefficient - sty[j])).abs() < TOL, "{}: reduced cost {d}", r.id);
        let (at_lower, at_upper) = ((sol[j] - r.lower_bound).abs() < TOL, (sol[j] - r.upper_bound).abs() < TOL);
        let ok = match (at_lower, at_upper) {
            (true, true) => true,
            (false, false) => d.abs() < TOL,
            (true, false) => d < TOL,
            (false, true) => d > -TOL,
        };
        assert!(ok, "{}: reduced cost {d} at {} in [{}, {}]", r.id, sol[j], r.lower_bound, r.upper_bound);
    }
}

/// Reactions, metabolites and genes equal, with flux bounds and
/// coefficients compared to `TOL` (SBML and MAT store them as text or
/// doubles, so they may not come back bit for bit).
fn assert_same(a: &Model, b: &Model, format: &str) {
    assert_eq!(
        a.reaction_ids().iter().collect::<Vec<_>>(),
        b.reaction_ids().iter().collect::<Vec<_>>(),
        "{format}: reaction ids"
    );
    assert_eq!(
        a.metabolite_ids().iter().collect::<Vec<_>>(),
        b.metabolite_ids().iter().collect::<Vec<_>>(),
        "{format}: metabolite ids"
    );
    assert_eq!(a.gene_ids().iter().collect::<Vec<_>>(), b.gene_ids().iter().collect::<Vec<_>>(), "{format}: gene ids");
    for (x, y) in a.reactions().iter().zip(b.reactions()) {
        assert!(
            (x.lower_bound - y.lower_bound).abs() < TOL && (x.upper_bound - y.upper_bound).abs() < TOL,
            "{format}: bounds of {}",
            x.id
        );
        assert!((x.objective_coefficient - y.objective_coefficient).abs() < TOL, "{format}: objective of {}", x.id);
        // in metabolite order: a matrix format (MAT) doesn't keep the
        // order an equation listed them in
        let sorted = |r: &fluxome::Reaction| {
            let mut m = r.metabolites.clone();
            m.sort_by_key(|t| t.0);
            m
        };
        let (p, q) = (sorted(x), sorted(y));
        let same = p.len() == q.len() && p.iter().zip(&q).all(|(s, t)| s.0 == t.0 && (s.1 - t.1).abs() < TOL);
        assert!(same, "{format}: stoichiometry of {}: {p:?} vs {q:?}", x.id);
        let j = a.reaction_index(&x.id).unwrap();
        assert_eq!(a.gene_rule(j), b.gene_rule(j), "{format}: rule of {}", x.id);
    }
}

proptest! {
    #![proptest_config(ProptestConfig { cases: 200, ..ProptestConfig::default() })]

    #[test]
    fn files_round_trip(model in model()) {
        let dir = std::env::temp_dir().join(format!("fluxome-props-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        for ext in ["json", "xml", "mat", "json.gz"] {
            let path = dir.join(format!("m.{ext}"));
            fluxome::write(&model, &path).unwrap();
            assert_same(&model, &fluxome::read(&path).unwrap(), ext);
        }
    }

    #[test]
    fn optima_are_proven(model in model()) {
        if let Ok(sol) = model.fba() {
            assert_optimal(&model, &sol);
        }
    }

    #[test]
    fn fva_contains_the_optimum(model in model()) {
        let Ok(sol) = model.fba() else { return Ok(()) };
        let ranges = model.fva().fraction(1.0).run().unwrap();
        for (j, (id, min, max)) in ranges.iter().enumerate() {
            prop_assert!(min <= max + TOL, "{id}: [{min}, {max}]");
            prop_assert!(sol[j] >= min - TOL && sol[j] <= max + TOL, "{id}: {} outside [{min}, {max}]", sol[j]);
        }
    }

    #[test]
    fn deletions_never_help(model in model()) {
        let Ok(sol) = model.fba() else { return Ok(()) };
        let res = model.deletions().pairs().run().unwrap();
        prop_assert!((res.wild_type - sol.objective).abs() < TOL);
        // a deletion fixes fluxes at zero, which only restricts the model
        // when zero was allowed: a reaction forced to carry flux, once
        // deleted, can free others
        let restricts = model.reactions().iter().all(|r| r.lower_bound <= 0.0 && r.upper_bound >= 0.0);
        for d in res.iter() {
            if let (true, Some(z)) = (restricts, d.objective) {
                prop_assert!(z <= res.wild_type + TOL, "deleting {d} raised the optimum to {z}");
            }
            // the same deletion, made on the model, agrees
            let mutant = model.without_genes(d.ids.iter().map(String::as_str)).unwrap();
            let direct = mutant.fba().ok().map(|s| s.objective);
            match (d.objective, direct) {
                (Some(a), Some(b)) => prop_assert!((a - b).abs() < TOL, "{d}: {a} vs {b}"),
                (a, b) => prop_assert_eq!(a.is_some(), b.is_some(), "{}: {:?} vs {:?}", d, a, b),
            }
        }
    }

    #[test]
    fn pfba_keeps_the_optimum_with_less_flux(model in model()) {
        let Ok(sol) = model.fba() else { return Ok(()) };
        let p = model.pfba().run().unwrap();
        prop_assert!((p.objective - sol.objective).abs() < TOL * (1.0 + sol.objective.abs()));
        let total = |s: &Solution| s.fluxes.iter().map(|v| v.abs()).sum::<f64>();
        prop_assert!(total(&p) <= total(&sol) + TOL, "pFBA {} vs FBA {}", total(&p), total(&sol));
    }
}

/// The generator makes models worth checking: some feasible with a nonzero
/// optimum, some where deletions can only restrict, and some with forced
/// fluxes (the case that broke the pair-deletion shortcut).
#[test]
fn generated_models_are_varied() {
    use proptest::strategy::ValueTree;
    let mut runner = proptest::test_runner::TestRunner::deterministic();
    let (mut nonzero, mut restricting, mut forced) = (0, 0, 0);
    let n = 500;
    for _ in 0..n {
        let m = model().new_tree(&mut runner).unwrap().current();
        let feasible = m.fba().is_ok_and(|s| s.objective.abs() > 1e-9);
        let zero_allowed = m.reactions().iter().all(|r| r.lower_bound <= 0.0 && r.upper_bound >= 0.0);
        nonzero += feasible as usize;
        restricting += (feasible && zero_allowed) as usize;
        forced += !zero_allowed as usize;
    }
    assert!(nonzero >= n / 4, "{nonzero} of {n} feasible with a nonzero optimum");
    assert!(restricting >= n / 10, "{restricting} of {n} feasible with every flux allowed to be zero");
    assert!(forced >= n / 10, "{forced} of {n} with a forced flux");
}

// These checks need no solver, so we can try more cases cheaply.
proptest! {
    #![proptest_config(ProptestConfig::with_cases(1024))]

    #[test]
    fn ids_follow_first_insertion(keys in prop::collection::vec("[aAé界0-3]{1,3}", 1..80)) {
        let mut model = Model::default();
        let mut expected = Vec::new();
        for key in &keys {
            let i = expected.iter().position(|id| id == key).unwrap_or_else(|| {
                expected.push(key.clone());
                expected.len() - 1
            });
            prop_assert_eq!(model.gene_or_insert(key), i);
            prop_assert_eq!(model.gene_index(key), Some(i));
        }
        prop_assert!(model.gene_ids().iter().eq(expected.iter()));
        for (i, id) in expected.iter().enumerate() {
            prop_assert_eq!(model.gene_ids().id(i), id);
            prop_assert_eq!(&model.genes()[i].id, id);
        }
    }

    #[test]
    fn duplicate_edits_restore_the_last_committed_order(
        n in 2..64usize, shift in any::<prop::sample::Index>(), duplicate in any::<prop::sample::Index>()
    ) {
        let mut model = Model::default();
        let mut ids: Vec<_> = (0..n).map(|i| format!("item{i}")).collect();
        for id in &ids {
            model.gene_or_insert(id);
        }
        let offset = shift.index(n);
        ids.rotate_left(offset);
        model.genes_mut().rotate_left(offset);
        let i = duplicate.index(n);
        let failed = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            let mut items = model.genes_mut();
            items.reverse();
            items[i].id = items[(i + 1) % n].id.clone();
        }));
        prop_assert!(failed.is_err());
        for (j, id) in ids.iter().enumerate() {
            prop_assert_eq!(&model.genes()[j].id, id);
            prop_assert_eq!(model.gene_index(id), Some(j));
            prop_assert_eq!(model.gene_ids().id(j), id);
        }
    }

    #[test]
    fn names_survive_escaping(name in r#"[a-z0-9é界😀&<>"' \n\r\t]{0,60}"#) {
        for (path, text) in documents(&name) {
            let (read, _) = io::read_bytes(path, text.as_bytes()).unwrap();
            prop_assert_eq!(&read.name, &name, "{}", path);
        }
    }
}

fn documents(name: &str) -> [(&'static str, String); 2] {
    let mut model = Model::new("example");
    model.name = name.into();
    model.add_reaction(fluxome::Reaction { id: "item".into(), ..Default::default() }).unwrap();
    [("m.json", io::json::to_string(&model).unwrap()), ("m.xml", io::sbml::to_string(&model).unwrap())]
}

#[test]
fn every_truncated_document_is_rejected() {
    for (path, text) in documents("界 & <example>") {
        let bytes = text.trim_end().as_bytes();
        io::read_bytes(path, bytes).unwrap();
        for end in 0..bytes.len() {
            assert!(io::read_bytes(path, &bytes[..end]).is_err(), "{path} accepted {end} of {} bytes", bytes.len());
        }
    }
}
