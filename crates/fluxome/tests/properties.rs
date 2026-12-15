//! Properties that hold for every model, checked on random small networks:
//! file round trips, optimality, and the relations between analyses (FVA
//! contains the optimum, deletions never help, pFBA keeps the optimum with
//! no more flux). The fixed examples elsewhere check the numbers; these
//! check the rules on networks nobody wrote by hand.

mod common;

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

proptest! {
    #![proptest_config(ProptestConfig { cases: 200, ..ProptestConfig::default() })]

    #[test]
    fn files_round_trip(mut model in model(), maximize in any::<bool>(), charge in -10..=10i32) {
        model.maximize = maximize;
        model.name = "model & 界".into();
        // Without explicit compartments, the MAT reader infers them from ID suffixes.
        model.compartments_mut().push(fluxome::Compartment { id: "cell".into(), name: "Cell".into() });
        for m in model.metabolites_mut().iter_mut() {
            m.compartment = "cell".into();
        }
        model.metabolites_mut()[0].charge = Some(charge);
        model.constrain("limit", [("R1", -0.5), ("R0", 1.0)], ..=3.0).unwrap();
        let dir = tempfile::tempdir().unwrap();
        for ext in ["json", "xml", "mat", "json.gz", "xml.gz", "mat.gz"] {
            let path = dir.path().join(format!("m.{ext}"));
            fluxome::write(&model, &path).unwrap();
            common::assert_same(&model, &fluxome::read(&path).unwrap(), ext);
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

    // Reference constraints by name independently of the model's numeric slots.
    #[test]
    fn edits_keep_references(steps in prop::collection::vec((0..13u8, 0..8u8, 0..8u8), 32..129)) {
        let mut m = Model::default();
        let mut ids = Vec::<String>::new();
        let mut links = Vec::<(String, Vec<String>)>::new();
        for (op, a, b) in steps {
            let (id, other) = (format!("r{a}"), format!("r{b}"));
            let pos = ids.iter().position(|x| x == &id);
            match op {
                0 | 1 => {
                    let result = m.add_reaction(fluxome::Reaction { id: id.clone(), ..Default::default() });
                    prop_assert_eq!(result.is_ok(), pos.is_none());
                    if pos.is_none() { ids.push(id); }
                }
                2 => {
                    prop_assert_eq!(m.remove_reactions([&*id]).is_ok(), pos.is_some());
                    ids.retain(|x| x != &id);
                    for (_, names) in &mut links { names.retain(|x| x != &id); }
                }
                3 | 9 => {
                    let available = id == other || !ids.contains(&other);
                    if op == 9 {
                        prop_assert_eq!(m.rename_reaction(&id, &other).is_ok(), pos.is_some() && available);
                    }
                    if let Some(i) = pos && available {
                        if op == 3 { m.reactions_mut()[i].id = other.clone(); }
                        ids[i] = other.clone();
                        for (_, names) in &mut links {
                            for name in names.iter_mut().filter(|x| **x == id) { name.clone_from(&other); }
                        }
                    }
                }
                4 => {
                    let expected = !links.iter().any(|(key, _)| key == &id);
                    let result = m.constrain(&id, ids.iter().map(|x| (x.as_str(), 1.)), ..=1.);
                    prop_assert_eq!(result.is_ok(), expected);
                    if expected { links.push((id, ids.clone())); }
                }
                5 => {
                    m.reactions_mut().reverse();
                    ids.reverse();
                }
                6 => {
                    if let Some(i) = pos {
                        let j = b as usize % ids.len();
                        m.reactions_mut().swap(i, j);
                        ids.swap(i, j);
                    }
                }
                7 => {
                    let before = io::json::to_string(&m).unwrap();
                    prop_assert!(m.remove_reactions([id.as_str(), "absent"]).is_err());
                    prop_assert_eq!(io::json::to_string(&m).unwrap(), before);
                }
                8 => {
                    m = io::json::parse(&io::json::to_string(&m).unwrap()).unwrap();
                }
                10 => {
                    if !ids.is_empty() {
                        let n = ids.len();
                        ids.rotate_left(a as usize % n);
                        ids[..=b as usize % n].reverse();
                    }
                    m.reorder_reactions(&ids).unwrap();
                }
                11 => {
                    let mut invalid = ids.clone();
                    invalid.push(id);
                    prop_assert!(m.reorder_reactions(invalid).is_err());
                }
                _ => {
                    let expected = links.iter().any(|(key, _)| key == &id);
                    prop_assert_eq!(m.remove_constraints([&*id]).is_ok(), expected);
                    links.retain(|(key, _)| key != &id);
                }
            }
            m.validate().unwrap();
            prop_assert_eq!(m.num_reactions(), ids.len());
            prop_assert_eq!(m.constraints().len(), links.len());
            for (i, name) in ids.iter().enumerate() {
                prop_assert_eq!(m.reaction_index(name), Some(i));
                prop_assert_eq!(&m.reactions()[i].id, name);
            }
            for (i, (key, expected)) in links.iter().enumerate() {
                prop_assert_eq!(m.constraint_index(key), Some(i));
                let c = &m.constraints()[i];
                prop_assert_eq!(&c.id, key);
                prop_assert!(c.reactions.iter().map(|&(j, _)| &m.reactions()[j].id).eq(expected));
            }
        }
    }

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
