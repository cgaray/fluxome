//! Re-solving one problem many times: growth as a function of the glucose and
//! oxygen supply, and a shared capacity constraint.
//!
//! Run with `cargo run --release --example scan`.

use fluxome::Solution;

fn main() -> fluxome::Result<()> {
    let model = fluxome::read(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/e_coli_core.json"))?;

    // ANCHOR: scan
    let mut lp = model.problem();
    println!("glucose  oxygen  growth");
    for glucose in [2.0, 5.0, 10.0] {
        for oxygen in [0.0, 5.0, 20.0] {
            // uptake is negative flux through an exchange reaction
            lp.set_bounds("EX_glc__D_e", -glucose..=1000.0)?;
            lp.set_bounds("EX_o2_e", -oxygen..=1000.0)?;
            // each solve starts from the previous one's basis
            match lp.solve() {
                Ok(sol) => println!("{glucose:>7}  {oxygen:>6}  {:.4}", sol.objective),
                // not even the fixed maintenance demand (ATPM) can be met
                Err(e) if e.is_infeasible() => println!("{glucose:>7}  {oxygen:>6}  infeasible"),
                Err(e) => return Err(e),
            }
        }
    }
    // ANCHOR_END: scan

    // ANCHOR: constraint
    // a shared budget: the two ATP-producing steps of lower glycolysis
    // together carry at most 12 mmol/gDW/h (they carry 17.8 at the optimum);
    // PGK runs backwards (negative flux) in glycolysis
    let mut capped = model.clone();
    capped.constrain("atp_budget", [("PGK", -1.0), ("PYK", 1.0)], ..=12.0)?;

    let (before, after) = (model.fba()?, capped.fba()?);
    let budget = |s: &Solution| -s["PGK"] + s["PYK"];
    println!("PGK + PYK  {:.2} -> {:.2}", budget(&before), budget(&after));
    println!("growth     {:.4} -> {:.4}", before.objective, after.objective);
    println!("dual of the budget  {:.4}", after.dual("atp_budget")?);
    // ANCHOR_END: constraint
    Ok(())
}
