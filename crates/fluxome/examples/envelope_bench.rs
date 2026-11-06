//! Times production envelopes, a phase plane and minimal media with each
//! available solver:
//! `cargo run --release --features highs --example envelope_bench -- MODEL [solver..]`.

use std::time::Instant;

use fluxome::Solver;

fn main() -> fluxome::Result<()> {
    let mut args = std::env::args().skip(1);
    let path = args.next().expect("usage: envelope_bench MODEL [solver..]");
    let solvers: Vec<Solver> = match args.map(|s| s.parse()).collect::<Result<Vec<_>, _>>()? {
        s if s.is_empty() => Solver::available().collect(),
        s => s,
    };
    let model = fluxome::read(path)?;
    println!("{} reactions, {} metabolites", model.num_reactions(), model.num_metabolites());
    for solver in solvers {
        println!("{solver}:");
        let t = Instant::now();
        let e = model.envelope("EX_ac_e").points(20).solver(solver).run()?;
        println!("  envelope of EX_ac_e vs growth, 20 points: {:.2?} (max at x = 0: {:?})", t.elapsed(), e[0].max);
        let t = Instant::now();
        let e = model.envelope("EX_ac_e").x(["EX_glc__D_e"]).points(20).solver(solver).run()?;
        println!("  envelope of EX_ac_e vs EX_glc__D_e, 20 points: {:.2?} (max at x = min: {:?})", t.elapsed(), e[0].max);
        let t = Instant::now();
        let p = model.phase_plane("EX_glc__D_e", "EX_o2_e").points(20).solver(solver).run()?;
        let best = p.iter().filter_map(|q| q.objective).fold(f64::NEG_INFINITY, f64::max);
        println!("  phase plane 20x20: {:.2?} (best objective {best:.6})", t.elapsed());
        let t = Instant::now();
        let m = model.minimal_medium().growth(0.1).solver(solver).run()?;
        println!("  minimal medium (LP): {:.2?} (total {:.6}, {} components)", t.elapsed(), m.total(), m.len());
        let t = Instant::now();
        let m = model.minimal_medium().growth(0.1).minimize_components().solver(solver).run()?;
        println!("  minimal medium (MILP): {:.2?} (total {:.6}, {} components: {:?})", t.elapsed(), m.total(), m.len(), m.ids());
    }
    Ok(())
}
