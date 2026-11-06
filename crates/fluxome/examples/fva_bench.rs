//! Times FBA, FVA and single gene deletions with each available solver:
//! `cargo run --release --features highs --example fva_bench -- MODEL [solver..]`.

use std::time::Instant;

use fluxome::Solver;

fn main() -> fluxome::Result<()> {
    let mut args = std::env::args().skip(1);
    let path = args.next().expect("usage: fva_bench MODEL [solver..]");
    let solvers: Vec<Solver> = match args.map(|s| s.parse()).collect::<Result<Vec<_>, _>>()? {
        s if s.is_empty() => Solver::available().collect(),
        s => s,
    };
    let model = fluxome::read(path)?;
    println!("{} reactions, {} metabolites", model.num_reactions(), model.num_metabolites());
    for solver in solvers {
        let t = Instant::now();
        let z = model.problem_with(solver)?.optimize()?;
        let fba = t.elapsed();
        let t = Instant::now();
        let fva = model.fva().solver(solver).run()?;
        let fva_time = t.elapsed();
        let t = Instant::now();
        let deletions = model.deletions().solver(solver).run()?;
        let del_time = t.elapsed();
        let width: f64 = fva.ranges.iter().map(|(lo, hi)| (hi - lo).min(1e4)).sum();
        println!(
            "{solver:>8}: fba {fba:.2?} (z = {z:.6}) | fva {fva_time:.2?} (sum of widths {width:.3}) | gene deletions {del_time:.2?} ({} lethal)",
            deletions.lethal(0.01).count()
        );
    }
    Ok(())
}
