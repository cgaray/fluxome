//! Times FVA-style solves on a model, warm-started and cold:
//! `cargo run --release --example fva_bench -- MODEL`.

use std::time::Instant;

fn main() -> fluxome::Result<()> {
    let path = std::env::args().nth(1).expect("usage: fva_bench MODEL");
    let model = fluxome::read(path)?;
    let mut p = model.problem();
    let z = p.optimize()?;
    let objective = p.objective();
    p.add_row(&objective, z * (1.0 - 1e-9)..);
    let t = Instant::now();
    let s = p.solve()?;
    println!("cold re-solve: {:?}, {} iterations", t.elapsed(), s.iterations);
    let n = 200.min(model.num_reactions());
    for (warm, concurrent) in [(true, false), (false, true), (false, false)] {
        p.options_mut().concurrent = concurrent;
        let (mut iterations, mut failed) = (0, 0);
        let t = Instant::now();
        for j in 0..n {
            for maximize in [false, true] {
                if !warm {
                    p.clear_basis();
                }
                p.set_column_objective(&[(j, 1.0)], maximize);
                match p.solve() {
                    Ok(s) => iterations += s.iterations,
                    Err(_) => failed += 1,
                }
            }
        }
        let solves = 2 * n as u32;
        println!(
            "warm={warm} concurrent={concurrent}: {solves} solves in {:?} ({:?}/solve), {iterations} iterations, {failed} not optimal",
            t.elapsed(),
            t.elapsed() / solves
        );
    }
    Ok(())
}
