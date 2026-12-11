//! Times E-Flux, GIMME and iMAT on synthetic expression with each available
//! solver: `cargo run --release --features highs --example expression_bench -- MODEL [solver..]`.

use std::time::{Duration, Instant};

use fluxome::{Expression, Solver};

fn main() -> fluxome::Result<()> {
    let mut args = std::env::args().skip(1);
    let path = args.next().expect("usage: expression_bench MODEL [solver..]");
    let solvers: Vec<Solver> = match args.map(|s| s.parse()).collect::<Result<Vec<_>, _>>()? {
        s if s.is_empty() => Solver::available().collect(),
        s => s,
    };
    let model = fluxome::read(path)?;
    // deterministic pseudo-random values in [1, 100]
    let expr: Expression =
        model.genes().iter().enumerate().map(|(i, g)| (g.id.clone(), 1.0 + ((i * 7919 + 13) % 100) as f64)).collect();
    println!("{} reactions, {} genes", model.num_reactions(), model.num_genes());
    let ms = |d: Duration| format!("{:.1} ms", d.as_secs_f64() * 1e3);
    for solver in solvers {
        let t = Instant::now();
        let eflux = model.eflux(&expr).solver(solver).run()?;
        println!("{solver:>8}: eflux {} (z = {:.6})", ms(t.elapsed()), eflux.objective);
        let t = Instant::now();
        let gimme = model.gimme(&expr).solver(solver).run()?;
        println!("{solver:>8}: gimme {} (inconsistency {:.3})", ms(t.elapsed()), gimme.inconsistency);
        let t = Instant::now();
        let imat = model.imat(&expr).solver(solver).run()?;
        println!(
            "{solver:>8}: imat {} (score {} of {} high + {} low)",
            ms(t.elapsed()),
            imat.score(),
            imat.high.len(),
            imat.low.len()
        );
    }
    Ok(())
}
