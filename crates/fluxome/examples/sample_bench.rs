//! Times flux sampling and checks the samples' feasibility:
//! `cargo run --release --example sample_bench -- MODEL [n] [fraction]`.

use std::time::Instant;

fn main() -> fluxome::Result<()> {
    let mut args = std::env::args().skip(1);
    let path = args.next().expect("usage: sample_bench MODEL [n] [fraction]");
    let n: usize = args.next().map_or(1000, |s| s.parse().expect("a sample count"));
    let fraction: Option<f64> = args.next().map(|s| s.parse().expect("a fraction"));
    let model = fluxome::read(path)?;
    println!("{} reactions, {} metabolites", model.num_reactions(), model.num_metabolites());
    let t = Instant::now();
    let mut sampler = model.sample(n);
    if let Some(f) = fraction {
        sampler = sampler.fraction(f);
    }
    let samples = sampler.run()?;
    let time = t.elapsed();
    let rows = model.stoichiometry_rows();
    let (mut balance, mut bounds) = (0.0f64, 0.0f64);
    for v in &samples {
        for row in &rows {
            balance = balance.max(row.iter().map(|&(j, c)| c * v[j]).sum::<f64>().abs());
        }
        for (r, &x) in model.reactions().iter().zip(v) {
            bounds = bounds.max(r.lower_bound - x).max(x - r.upper_bound);
        }
    }
    println!("{} samples in {time:.2?}: max |S v| {balance:.2e}, max bound violation {bounds:.2e}", samples.num_samples());
    Ok(())
}
