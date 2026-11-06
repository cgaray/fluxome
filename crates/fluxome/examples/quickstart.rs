//! A first flux balance analysis: read E. coli's core model, maximize growth,
//! read the answer.
//!
//! Run with `cargo run --example quickstart`.

fn main() -> fluxome::Result<()> {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/e_coli_core.xml");
    // ANCHOR: fba
    let model = fluxome::read(path)?;
    println!(
        "{}: {} reactions, {} metabolites, {} genes",
        model.id,
        model.num_reactions(),
        model.num_metabolites(),
        model.num_genes()
    );

    let sol = model.fba()?;
    println!("growth rate  {:.4} /h", sol.objective);
    for id in ["EX_glc__D_e", "EX_o2_e", "EX_co2_e", "EX_ac_e"] {
        println!("{id:<12} {:>8.3} mmol/gDW/h", sol[id]);
    }
    // ANCHOR_END: fba
    assert!((sol.objective - 0.873_921_506_968).abs() < 1e-6);
    Ok(())
}
