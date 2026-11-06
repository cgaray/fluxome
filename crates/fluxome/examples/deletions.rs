//! Gene essentiality on E. coli's core model: delete each gene in turn and
//! list those without which the cell can't grow.
//!
//! Run with `cargo run --release --example deletions`.

fn main() -> fluxome::Result<()> {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/e_coli_core.json");
    // ANCHOR: essential
    let model = fluxome::read(path)?;
    let deletions = model.deletions().run()?;

    // lethal: growth below 1% of the wild type's, or none at all
    let mut essential: Vec<String> = deletions.lethal(0.01).map(|d| d.to_string()).collect();
    essential.sort();
    println!("{} of {} genes are essential:", essential.len(), model.num_genes());
    println!("{}", essential.join(" "));
    // ANCHOR_END: essential

    // ANCHOR: reduced
    // genes whose loss slows growth without stopping it, grouped by growth
    let mut slower: Vec<(f64, String)> = deletions
        .iter()
        .filter_map(|d| Some((d.relative?, d.to_string())))
        .filter(|&(r, _)| r > 0.01 && r < 0.95)
        .map(|(r, id)| ((1000.0 * r).round() / 10.0, id))
        .collect();
    slower.sort_by(|a, b| a.partial_cmp(b).unwrap());
    for group in slower.chunk_by(|a, b| a.0 == b.0) {
        let genes: Vec<&str> = group.iter().map(|g| g.1.as_str()).collect();
        println!("{:>5.1}%  {}", group[0].0, genes.join(" "));
    }
    // ANCHOR_END: reduced
    Ok(())
}
