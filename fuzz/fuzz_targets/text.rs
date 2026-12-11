//! The small text parsers: reaction equations, gene rules and chemical
//! formulas. None panics, a parsed gene rule writes back to the same rule,
//! and a reaction built from an equation and a rule solves or fails cleanly.
#![no_main]

use fluxome::Model;
use fluxome::formula::Formula;
use fluxome::gpr::Expr;
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let Ok(text) = std::str::from_utf8(data) else { return };
    let mut lines = text.splitn(2, '\n');
    let (equation, rule) = (lines.next().unwrap_or(""), lines.next().unwrap_or(""));

    let _ = text.parse::<Formula>();

    if let Ok(Some(expr)) = Expr::parse(rule) {
        let mut names: Vec<String> = Vec::new();
        let gpr = resolve(&expr, &mut names);
        let written = gpr.to_string_with(&|i| names[i].clone());
        let again = Expr::parse(&written).expect("a written rule parses").expect("and isn't empty");
        assert_eq!(resolve(&again, &mut names), gpr, "{rule:?} wrote {written:?}");
    }

    let mut model = Model::new("fuzz");
    if let Ok(r) = model.reaction("r", equation) {
        let _ = r.rule(rule);
        let _ = model.maximize("r");
        let _ = model.fba();
    }
});

/// Resolves gene names to indices in `names`, adding new ones.
fn resolve(expr: &Expr, names: &mut Vec<String>) -> fluxome::gpr::Gpr {
    expr.resolve(&mut |g: &str| match names.iter().position(|n| n == g) {
        Some(i) => i,
        None => {
            names.push(g.to_string());
            names.len() - 1
        }
    })
}
