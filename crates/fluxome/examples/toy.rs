//! Building a model in code: a small network with two routes from a nutrient
//! to a product, gene rules, and the main analyses on it.
//!
//! Run with `cargo run --example toy`.

use fluxome::Model;

fn main() -> fluxome::Result<()> {
    // ANCHOR: build
    // uptake of A; A -> B directly, or in two steps A -> C -> B; export of B
    let mut m = Model::new("toy");
    m.reaction("uptake", "-> A")?.upper(10.0);
    m.reaction("direct", "A -> B")?.rule("g1 or g2")?; // isozymes
    m.reaction("step1", "A -> C")?.rule("g3 and g4")?; // a complex
    m.reaction("step2", "C -> B")?.rule("g3 and g4")?;
    m.reaction("export", "B ->")?;
    m.maximize("export")?;
    // ANCHOR_END: build

    // ANCHOR: analyze
    let sol = m.fba()?;
    println!("FBA   export {:.0}", sol.objective);

    let p = m.pfba().run()?;
    let fluxes: Vec<String> = p.iter().map(|(id, v)| format!("{id}={v:.0}")).collect();
    println!("pFBA  total flux {:.0}: {}", p.total_flux(), fluxes.join(" "));

    for (id, min, max) in m.fva().run()?.iter() {
        println!("FVA   {id:<7} [{min:.0}, {max:.0}]");
    }

    for d in &m.deletions().run()? {
        println!("del   {d}: export {:.0}", d.objective.unwrap_or(0.0));
    }
    for d in &m.deletions().only(["g1", "g2"]).pairs().run()? {
        println!("del   {d}: export {:.0}", d.objective.unwrap_or(0.0));
    }
    // ANCHOR_END: analyze
    Ok(())
}
