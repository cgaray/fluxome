use std::time::Instant;
fn main() -> fluxome::Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let model = fluxome::read(&a[1])?;
    for _ in 0..3 {
        let t = Instant::now();
        let mut p = model.problem();
        let build = t.elapsed();
        let s = p.solve()?;
        let solve = t.elapsed() - build;
        let t2 = Instant::now();
        p.solve()?;
        println!("build {build:?} cold solve {solve:?} ({} it) warm re-solve {:?}", s.iterations, t2.elapsed());
    }
    for threads in [1, 0] {
        let mut p = model.problem();
        p.set_threads(threads);
        let t = Instant::now();
        p.solve()?;
        println!("threads={threads}: {:?}", t.elapsed());
    }
    Ok(())
}
