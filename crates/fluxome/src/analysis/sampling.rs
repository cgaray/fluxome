//! Flux sampling with OptGP (Megchelenbrink et al. 2014), the parallel
//! variant of artificial centering hit-and-run (ACHR, Kaufman & Smith 1998)
//! that cobrapy uses by default.
//!
//! 1. **Warmup.** Every reaction is minimized and maximized, as in FVA (in
//!    parallel and warm-started; a side that an earlier solution already
//!    reaches needs no LP). The optimal flux distributions are the warmup
//!    points, and their mean is the center.
//! 2. **Reduction.** Reactions with no range are fixed. The remaining
//!    equalities, mass balance plus any constraint (or objective cutoff) that
//!    every warmup point meets with equality, are factored once (a
//!    rank-revealing QR), for projecting points back onto them.
//! 3. **Chains.** Each chain walks from a point near a warmup point. A step
//!    goes along the direction from the chain's center to a random warmup
//!    point, to a uniformly random point of the segment the bounds and
//!    inequality rows leave. Such directions satisfy the equalities, so the
//!    walk stays in the flux space; each sample is projected back onto the
//!    equalities to remove rounding drift. Every `thinning` steps a sample
//!    is kept and folded into the chain's center.
//!
//! Chains run in parallel; their number and random streams depend only on
//! the seed and the sample count, so results are the same on any number of
//! threads.

use std::fmt;
use std::ops::Index;
use std::sync::OnceLock;

use rayon::prelude::*;

use crate::analysis::{keep_optimum, problem_for};
use crate::ids::{Ids, Key};
use crate::solver::FeasibleLp;
use crate::{Error, FluxProblem, Model, Solution, Solver, Status};

/// Chains walked in parallel (fewer if fewer samples are asked for). Fixed,
/// so that the samples don't depend on the number of threads.
const CHAINS: usize = 32;
/// Chunks of reactions whose warmup LPs are solved in turn, warm-started.
const WARMUP_CHUNKS: usize = 64;
/// A reaction or row whose values over the warmup points differ by less than
/// this (relative to their magnitude, at least 1) is fixed.
const FIXED: f64 = 1e-9;

/// A flux sampler for a model; see [`Model::sample`].
#[must_use = "call .run() to sample"]
pub struct Sampler<'a> {
    model: &'a Model,
    n: usize,
    fraction: Option<f64>,
    thinning: usize,
    seed: u64,
    solver: Option<Solver>,
}

impl Model {
    /// Samples `n` flux distributions uniformly from the model's feasible
    /// flux space, with OptGP: `model.sample(1000).run()?`. Keep the
    /// objective near its optimum with `.fraction(0.9)`; samples are
    /// reproducible for a given `.seed(..)`.
    pub fn sample(&self, n: usize) -> Sampler<'_> {
        Sampler { model: self, n, fraction: None, thinning: 100, seed: 0, solver: None }
    }
}

impl Sampler<'_> {
    /// Keep the objective within this fraction of its optimum, in `[0, 1]`,
    /// as FVA does. By default the objective is unconstrained.
    pub fn fraction(mut self, fraction: f64) -> Self {
        self.fraction = Some(fraction);
        self
    }

    /// Steps between kept samples (default 100). More steps make samples
    /// less correlated.
    pub fn thinning(mut self, thinning: usize) -> Self {
        self.thinning = thinning;
        self
    }

    /// Seed of the random walk (default 0); the same seed gives the same
    /// samples.
    pub fn seed(mut self, seed: u64) -> Self {
        self.seed = seed;
        self
    }

    /// Solve the warmup LPs with this solver instead of the default.
    pub fn solver(mut self, solver: Solver) -> Self {
        self.solver = Some(solver);
        self
    }

    pub fn run(self) -> Result<Samples, Error> {
        let m = self.model;
        if self.thinning == 0 {
            return Err(Error::Model("thinning must be at least 1".into()));
        }
        if m.num_reactions() == 0 {
            return Err(Error::Model("the model has no reactions to sample".into()));
        }
        let mut p = problem_for(m, self.solver)?;
        let mut kept = None;
        match self.fraction {
            Some(fraction) => {
                if !(0.0..=1.0).contains(&fraction) {
                    return Err(Error::Model(format!("fraction of the optimum {fraction} is not in [0, 1]")));
                }
                let objective = p.objective();
                let z = p.optimize()?;
                kept = Some((objective, keep_optimum(&mut p, z, fraction)?));
            }
            None => p.set_column_objective(&[], true),
        }
        // fails early if infeasible, and gives the threads a basis of this shape
        let first = match &mut kept {
            Some((_, k)) => k.solve(&mut p)?,
            None => p.solve()?,
        }
        .fluxes;
        let cutoff = kept.map(|(objective, k)| (objective, k.bounds));
        let n = m.num_reactions();
        let ids = m.reaction_ids();
        let warmup = warmup(&p, first)?;

        let mut rows: Vec<LinearRow> = m
            .stoichiometry_rows()
            .into_iter()
            .map(|terms| LinearRow { terms, lower: 0.0, upper: 0.0 })
            .chain(m.constraints.iter().map(|c| LinearRow {
                terms: c.reactions.clone(),
                lower: c.lower_bound,
                upper: c.upper_bound,
            }))
            .collect();
        if let Some((terms, (lower, upper))) = cutoff {
            rows.push(LinearRow { terms, lower, upper });
        }
        let bounds: Vec<(f64, f64)> = m.reactions.iter().map(|r| (r.lower_bound, r.upper_bound)).collect();
        let space = Space::new(&bounds, &rows, &warmup);
        drop(warmup);

        let chains = self.n.min(CHAINS);
        let stage = crate::progress::stage(self.n);
        let data: Vec<f64> = (0..chains)
            .into_par_iter()
            .map(|c| {
                // chain c keeps samples c, c + chains, ... so that every
                // prefix of the samples draws from all chains alike
                let count = (self.n + chains - 1 - c) / chains;
                let mut rng = Xoshiro256::new(self.seed, c as u64);
                space.chain(count, self.thinning, &mut rng, &stage)
            })
            .collect::<Vec<Vec<f64>>>()
            .into_iter()
            .flatten()
            .collect();
        // interleave the chains' samples
        let mut ordered = vec![0.0; self.n * n];
        let mut offsets = Vec::with_capacity(chains);
        let mut start = 0;
        for c in 0..chains {
            offsets.push(start);
            start += (self.n + chains - 1 - c) / chains * n;
        }
        for (i, row) in ordered.chunks_exact_mut(n).enumerate() {
            let (c, k) = (i % chains, i / chains);
            let from = offsets[c] + k * n;
            row.copy_from_slice(&data[from..from + n]);
        }
        Ok(Samples { ids: ids.clone(), reactions: n, data: ordered, columns: OnceLock::new() })
    }
}

/// The warmup points: `first`, a solution of `p`, and solutions minimizing
/// and maximizing each reaction. Reactions are taken in a fixed number of
/// chunks, each solved in turn from a copy of `p`, so the points (vertices
/// that depend on the warm starts) don't depend on the number of threads.
/// Within a chunk, a reaction that an earlier solution already has at a
/// bound needs no LP for that side, as in FVA.
fn warmup(p: &FluxProblem, first: Vec<f64>) -> Result<Vec<Vec<f64>>, Error> {
    let n = p.num_reactions();
    let bounds: Vec<(f64, f64)> = (0..n).map(|j| p.column_bounds(j)).collect();
    let at = |v: f64, bound: f64| bound.is_finite() && (v - bound).abs() <= 1e-9 * bound.abs().max(1.0);
    let reactions: Vec<usize> = (0..n).collect();
    let chunks: Vec<Vec<Vec<f64>>> = reactions
        .par_chunks(n.div_ceil(WARMUP_CHUNKS))
        .map(|chunk| {
            let mut p = p.clone();
            p.set_threads(1);
            let mut seen = vec![(false, false); n];
            let note = |seen: &mut [(bool, bool)], v: &[f64]| {
                for ((s, &x), &(lo, hi)) in seen.iter_mut().zip(v).zip(&bounds) {
                    s.0 |= at(x, lo);
                    s.1 |= at(x, hi);
                }
            };
            note(&mut seen, &first);
            let mut points = Vec::new();
            // all minimizations, then all maximizations: consecutive LPs stay
            // close (see FVA), unlike the two opposite extremes of a reaction
            for maximize in [false, true] {
                for &j in chunk {
                    if (maximize && seen[j].1) || (!maximize && seen[j].0) {
                        continue;
                    }
                    p.set_column_objective(&[(j, 1.0)], maximize);
                    let sol = match solve_capped(&mut p) {
                        Err(e) if e.is_unbounded() => {
                            return Err(Error::Model(format!(
                                "the flux of reaction {:?} is unbounded; sampling needs bounded fluxes",
                                p.reaction_ids().id(j)
                            )));
                        }
                        r => r?,
                    };
                    note(&mut seen, &sol.fluxes);
                    points.push(sol.fluxes);
                }
            }
            Ok(points)
        })
        .collect::<Result<_, Error>>()?;
    let mut points = vec![first];
    points.extend(chunks.into_iter().flatten());
    Ok(points)
}

/// A warm-started solve. With feasible, a warm start that takes more
/// iterations than twice the rows (it can wander for minutes on the
/// degenerate, loop-rich LPs of the whole flux space) is abandoned for a
/// cold solve; an iteration limit rather than a time limit keeps the result
/// deterministic.
fn solve_capped(p: &mut FluxProblem) -> Result<Solution, Error> {
    let cap = (2 * p.backend().num_rows() as u64).max(100);
    let Some(lp) = p.backend_mut::<FeasibleLp>() else {
        return p.solve();
    };
    lp.options_mut().iteration_limit = Some(cap);
    let warm = p.solve();
    let lp = p.backend_mut::<FeasibleLp>().expect("a feasible LP");
    lp.options_mut().iteration_limit = None;
    match warm {
        Err(Error::NotOptimal(Status::Stopped)) => {
            p.clear_basis();
            p.solve()
        }
        r => r,
    }
}

/// `sum c x[j] = b` over `(j, c)` terms, and `b`.
type Equality = (Vec<(usize, f64)>, f64);

/// `lower <= sum c v[j] <= upper` over `(j, c)` terms.
struct LinearRow {
    terms: Vec<(usize, f64)>,
    lower: f64,
    upper: f64,
}

fn dot(terms: &[(usize, f64)], x: &[f64]) -> f64 {
    terms.iter().map(|&(j, c)| c * x[j]).sum()
}

fn magnitude(lo: f64, hi: f64) -> f64 {
    lo.abs().max(hi.abs()).max(1.0)
}

/// The flux space reduced to its free reactions, with the warmup points.
struct Space {
    /// Every reaction's value, used for the fixed ones.
    fixed: Vec<f64>,
    /// Model index of each free reaction.
    free: Vec<usize>,
    lower: Vec<f64>,
    upper: Vec<f64>,
    /// Inequality rows over free indices, bounds net of the fixed reactions.
    inequalities: Vec<LinearRow>,
    projector: Projector,
    /// Warmup points over free indices, row-major.
    warmup: Vec<f64>,
    center: Vec<f64>,
}

impl Space {
    fn new(bounds: &[(f64, f64)], rows: &[LinearRow], warmup: &[Vec<f64>]) -> Space {
        let n = bounds.len();
        let mut range = vec![(f64::INFINITY, f64::NEG_INFINITY); n];
        for w in warmup {
            for (r, &v) in range.iter_mut().zip(w) {
                *r = (r.0.min(v), r.1.max(v));
            }
        }
        let mut fixed = vec![0.0; n];
        let mut free = Vec::new();
        let mut position = vec![usize::MAX; n];
        for j in 0..n {
            let (lo, hi) = range[j];
            if hi - lo <= FIXED * magnitude(lo, hi) {
                fixed[j] = (0.5 * (lo + hi)).clamp(bounds[j].0, bounds[j].1);
            } else {
                position[j] = free.len();
                free.push(j);
            }
        }

        // split rows into equalities (declared, or met with equality by every
        // warmup point) and inequalities, over free indices
        let mut equalities = Vec::new();
        let mut inequalities = Vec::new();
        for row in rows {
            let offset: f64 = row.terms.iter().filter(|(j, _)| position[*j] == usize::MAX).map(|&(j, c)| c * fixed[j]).sum();
            let terms: Vec<(usize, f64)> =
                row.terms.iter().filter(|(j, _)| position[*j] != usize::MAX).map(|&(j, c)| (position[j], c)).collect();
            if terms.is_empty() {
                continue;
            }
            if row.lower == row.upper {
                equalities.push((terms, row.lower - offset));
                continue;
            }
            let (lo, hi) = warmup
                .iter()
                .map(|w| dot(&row.terms, w))
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| (lo.min(v), hi.max(v)));
            if hi - lo <= FIXED * magnitude(lo, hi) {
                equalities.push((terms, 0.5 * (lo + hi) - offset));
            } else {
                inequalities.push(LinearRow { terms, lower: row.lower - offset, upper: row.upper - offset });
            }
        }
        let projector = Projector::new(free.len(), equalities);

        // warmup points over free indices, without exact duplicates
        let mut seen = std::collections::HashSet::new();
        let mut points = Vec::new();
        for w in warmup {
            let point: Vec<f64> = free.iter().map(|&j| w[j]).collect();
            if seen.insert(point.iter().map(|v| v.to_bits()).collect::<Vec<u64>>()) {
                points.extend(point);
            }
        }
        let k = free.len();
        let count = points.len().checked_div(k).unwrap_or(0);
        let mut center = vec![0.0; k];
        for w in points.chunks_exact(k.max(1)) {
            for (c, &v) in center.iter_mut().zip(w) {
                *c += v / count as f64;
            }
        }
        projector.project(&mut center);
        Space {
            fixed,
            lower: free.iter().map(|&j| bounds[j].0).collect(),
            upper: free.iter().map(|&j| bounds[j].1).collect(),
            free,
            inequalities,
            projector,
            warmup: points,
            center,
        }
    }

    fn num_warmup(&self) -> usize {
        self.warmup.len().checked_div(self.free.len()).unwrap_or(0)
    }

    fn warmup_point(&self, i: usize) -> &[f64] {
        let k = self.free.len();
        &self.warmup[i * k..(i + 1) * k]
    }

    /// `count` samples of one chain, row-major over all reactions.
    fn chain(&self, count: usize, thinning: usize, rng: &mut Xoshiro256, stage: &crate::progress::Stage) -> Vec<f64> {
        let k = self.free.len();
        let mut out = Vec::with_capacity(count * self.fixed.len());
        let mut full = self.fixed.clone();
        let warmups = self.num_warmup();
        if k == 0 || warmups == 0 {
            for _ in 0..count {
                out.extend_from_slice(&self.fixed);
            }
            return out;
        }
        let mut center = self.center.clone();
        let mut direction = vec![0.0; k];
        let delta = |direction: &mut [f64], center: &[f64], w: &[f64]| {
            for ((d, &c), &w) in direction.iter_mut().zip(center).zip(w) {
                *d = w - c;
            }
        };
        // start near a random warmup point, 95% of the way from the center
        let mut x = center.clone();
        delta(&mut direction, &center, self.warmup_point(rng.below(warmups)));
        self.step(&mut x, &direction, 0.95);
        let mut kept = 1.0;
        for _ in 0..count {
            for _ in 0..thinning {
                delta(&mut direction, &center, self.warmup_point(rng.below(warmups)));
                self.step(&mut x, &direction, rng.uniform());
            }
            self.projector.project(&mut x);
            for (&j, &v) in self.free.iter().zip(&x) {
                full[j] = v;
            }
            out.extend_from_slice(&full);
            stage.step();
            kept += 1.0;
            for (c, &v) in center.iter_mut().zip(&x) {
                *c += (v - *c) / kept;
            }
        }
        out
    }

    /// Moves `x` along `d` to the point at fraction `t` of the feasible
    /// segment through `x`.
    fn step(&self, x: &mut [f64], d: &[f64], t: f64) {
        let (mut lo, mut hi) = (f64::NEG_INFINITY, f64::INFINITY);
        let mut limit = |slack_low: f64, slack_high: f64, rate: f64| {
            if rate > 0.0 {
                lo = lo.max(slack_low / rate);
                hi = hi.min(slack_high / rate);
            } else if rate < 0.0 {
                lo = lo.max(slack_high / rate);
                hi = hi.min(slack_low / rate);
            }
        };
        for (((&xj, &dj), &l), &u) in x.iter().zip(d).zip(&self.lower).zip(&self.upper) {
            limit(l - xj, u - xj, dj);
        }
        for row in &self.inequalities {
            let value = dot(&row.terms, x);
            limit(row.lower - value, row.upper - value, dot(&row.terms, d));
        }
        // a point a rounding error outside its bounds may stay put
        let (lo, hi) = (lo.min(0.0), hi.max(0.0));
        if !(lo.is_finite() && hi.is_finite()) {
            return;
        }
        let alpha = lo + t * (hi - lo);
        for (((xj, &dj), &l), &u) in x.iter_mut().zip(d).zip(&self.lower).zip(&self.upper) {
            *xj = (*xj + alpha * dj).clamp(l, u);
        }
    }
}

/// Projection onto the equalities `A x = b` (over free reactions), from a
/// Householder QR of `A^T` with column pivoting: `A_r^T = Q_r R`, where
/// `A_r` are the independent rows. The nearest point is
/// `x - Q_r R^-T (A_r x - b_r)`.
struct Projector {
    /// The independent rows and their right-hand sides, in pivot order.
    rows: Vec<Equality>,
    /// Column `k` of `R`: entries `0..=k`.
    r: Vec<Vec<f64>>,
    /// Householder reflectors `I - beta v v^T` acting on entries `k..`.
    reflectors: Vec<(f64, Vec<f64>)>,
    n: usize,
}

impl Projector {
    fn new(n: usize, equalities: Vec<Equality>) -> Projector {
        let mut columns: Vec<Vec<f64>> = equalities
            .iter()
            .map(|(terms, _)| {
                let mut c = vec![0.0; n];
                for &(j, v) in terms {
                    c[j] += v;
                }
                c
            })
            .collect();
        let mut order: Vec<usize> = (0..columns.len()).collect();
        let mut norms: Vec<f64> = columns.iter().map(|c| c.iter().map(|v| v * v).sum()).collect();
        let largest = norms.iter().fold(0.0f64, |a, &b| a.max(b)).sqrt();
        let tolerance = 1e-9 * largest.max(1.0);
        let mut r = Vec::new();
        let mut reflectors = Vec::new();
        for k in 0..columns.len().min(n) {
            let p = (k..columns.len()).max_by(|&a, &b| norms[a].total_cmp(&norms[b])).expect("nonempty");
            columns.swap(k, p);
            norms.swap(k, p);
            order.swap(k, p);
            let x = &columns[k][k..];
            let norm = x.iter().map(|v| v * v).sum::<f64>().sqrt();
            if norm <= tolerance {
                break;
            }
            let alpha = if x[0] >= 0.0 { -norm } else { norm };
            let mut v = x.to_vec();
            v[0] -= alpha;
            let beta = 2.0 / v.iter().map(|a| a * a).sum::<f64>();
            let mut rk = columns[k][..k].to_vec();
            rk.push(alpha);
            r.push(rk);
            columns[k + 1..].par_iter_mut().zip(&mut norms[k + 1..]).with_min_len(16).for_each(|(c, norm)| {
                let tail = &mut c[k..];
                let s = beta * v.iter().zip(tail.iter()).map(|(a, b)| a * b).sum::<f64>();
                for (t, &a) in tail.iter_mut().zip(&v) {
                    *t -= s * a;
                }
                *norm = tail[1..].iter().map(|v| v * v).sum();
            });
            reflectors.push((beta, v));
        }
        let mut equalities: Vec<Option<Equality>> = equalities.into_iter().map(Some).collect();
        let rows = order[..r.len()].iter().map(|&i| equalities[i].take().expect("each row once")).collect();
        Projector { rows, r, reflectors, n }
    }

    fn residuals(&self, x: &[f64]) -> impl Iterator<Item = f64> {
        self.rows.iter().map(move |(terms, b)| dot(terms, x) - b)
    }

    /// The largest violation of an equality, relative to the point's size.
    #[cfg(test)]
    fn drift(&self, x: &[f64]) -> f64 {
        let size = x.iter().fold(1.0f64, |a, v| a.max(v.abs()));
        self.residuals(x).fold(0.0f64, |a, v| a.max(v.abs())) / size
    }

    fn project(&self, x: &mut [f64]) {
        let rank = self.r.len();
        if rank == 0 {
            return;
        }
        // R^T z = A_r x - b_r, forward substitution
        let mut z: Vec<f64> = self.residuals(x).collect();
        for k in 0..rank {
            let rk = &self.r[k];
            let s: f64 = rk[..k].iter().zip(&z[..k]).map(|(a, b)| a * b).sum();
            z[k] = (z[k] - s) / rk[k];
        }
        // y = Q_r z = H_0 ... H_{r-1} [z; 0]
        let mut y = vec![0.0; self.n];
        y[..rank].copy_from_slice(&z);
        for (k, (beta, v)) in self.reflectors.iter().enumerate().rev() {
            let tail = &mut y[k..];
            let s = beta * v.iter().zip(tail.iter()).map(|(a, b)| a * b).sum::<f64>();
            for (t, &a) in tail.iter_mut().zip(v) {
                *t -= s * a;
            }
        }
        for (xj, yj) in x.iter_mut().zip(y) {
            *xj -= yj;
        }
    }
}

/// xoshiro256** (Blackman & Vigna), seeded with splitmix64.
struct Xoshiro256([u64; 4]);

impl Xoshiro256 {
    /// The generator of stream `stream` for `seed`.
    fn new(seed: u64, stream: u64) -> Xoshiro256 {
        let mut s = seed ^ stream.wrapping_mul(0xd1b5_4a32_d192_ed03);
        let mut next = || {
            s = s.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = s;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^ (z >> 31)
        };
        Xoshiro256([next(), next(), next(), next()])
    }

    fn next_u64(&mut self) -> u64 {
        let s = &mut self.0;
        let result = s[1].wrapping_mul(5).rotate_left(7).wrapping_mul(9);
        let t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = s[3].rotate_left(45);
        result
    }

    /// Uniform in `[0, 1)`.
    fn uniform(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
    }

    /// Uniform in `0..n` (Lemire's multiply-shift; the bias is below 2^-40
    /// for any realistic `n`).
    fn below(&mut self, n: usize) -> usize {
        ((u128::from(self.next_u64()) * n as u128) >> 64) as usize
    }
}

/// Sampled flux distributions: a samples × reactions matrix. Index by
/// reaction id or index for that reaction's samples: `s["PGK"]` is a
/// `[f64]`; iterate over the points with [`Samples::iter`].
#[derive(Clone)]
pub struct Samples {
    ids: Ids,
    reactions: usize,
    /// Row-major: sample `i`'s flux of reaction `j` is `data[i * reactions + j]`.
    data: Vec<f64>,
    /// The transpose, built on first access to a reaction's samples.
    columns: OnceLock<Vec<f64>>,
}

impl fmt::Debug for Samples {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Samples({} samples of {} reactions)", self.num_samples(), self.reactions)
    }
}

impl Samples {
    pub fn num_samples(&self) -> usize {
        self.data.len() / self.reactions
    }

    pub fn num_reactions(&self) -> usize {
        self.reactions
    }

    pub fn reaction_ids(&self) -> &Ids {
        &self.ids
    }

    /// The whole matrix, row-major: one sample's fluxes after another, in
    /// model order.
    pub fn as_slice(&self) -> &[f64] {
        &self.data
    }

    /// Sample `i`'s fluxes, in model order.
    pub fn point(&self, i: usize) -> &[f64] {
        &self.data[i * self.reactions..(i + 1) * self.reactions]
    }

    /// The samples' fluxes, each in model order.
    pub fn iter(&self) -> std::slice::ChunksExact<'_, f64> {
        self.data.chunks_exact(self.reactions)
    }

    /// One reaction's flux in every sample.
    pub fn column(&self, reaction: impl Key) -> Result<&[f64], Error> {
        let j = self.ids.require(reaction)?;
        let s = self.num_samples();
        let columns = self.columns.get_or_init(|| {
            let mut t = vec![0.0; self.data.len()];
            for (i, row) in self.iter().enumerate() {
                for (j, &v) in row.iter().enumerate() {
                    t[j * s + i] = v;
                }
            }
            t
        });
        Ok(&columns[j * s..(j + 1) * s])
    }

    /// A reaction's mean flux, or NaN for an empty sample.
    pub fn mean(&self, reaction: impl Key) -> Result<f64, Error> {
        Ok(crate::stats::mean(self.column(reaction)?))
    }

    /// Sample standard deviation, or NaN for fewer than two observations.
    pub fn std_dev(&self, reaction: impl Key) -> Result<f64, Error> {
        Ok(crate::stats::std_dev(self.column(reaction)?))
    }

    /// The `q` quantile of a reaction's flux, `q` in `[0, 1]`, interpolating
    /// linearly between samples (numpy's default): `quantile("PGK", 0.5)`
    /// is the median. Empty samples return NaN.
    pub fn quantile(&self, reaction: impl Key, q: f64) -> Result<f64, Error> {
        if !(0.0..=1.0).contains(&q) {
            return Err(Error::Model(format!("quantile {q} is not in [0, 1]")));
        }
        Ok(crate::stats::quantile(self.column(reaction)?.iter().copied(), q).unwrap_or(f64::NAN))
    }
}

impl<K: Key> Index<K> for Samples {
    type Output = [f64];

    /// # Panics
    ///
    /// If the reaction is unknown; [`Samples::column`] returns an error
    /// instead.
    fn index(&self, reaction: K) -> &[f64] {
        self.column(reaction).unwrap_or_else(|e| panic!("{e}"))
    }
}

impl<'s> IntoIterator for &'s Samples {
    type Item = &'s [f64];
    type IntoIter = std::slice::ChunksExact<'s, f64>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn column(data: &[f64]) -> Samples {
        Samples { ids: Ids::from_iter("item", ["x"]), reactions: 1, data: data.to_vec(), columns: OnceLock::new() }
    }

    #[test]
    fn undefined_statistics_are_nan() {
        let empty = column(&[]);
        assert!(empty.mean(0).unwrap().is_nan());
        assert!(empty.quantile(0, 0.5).unwrap().is_nan());
        assert!(empty.std_dev(0).unwrap().is_nan());
        assert!(column(&[1.0]).std_dev(0).unwrap().is_nan());
    }

    #[test]
    fn mean_preserves_small_terms_and_avoids_overflow() {
        assert_eq!(column(&[1e16, 1.0, -1e16]).mean(0).unwrap(), 1.0 / 3.0);
        assert_eq!(column(&[f64::MAX; 3]).mean(0).unwrap(), f64::MAX);
    }

    #[test]
    fn sample_deviation_handles_offsets_and_extreme_scales() {
        assert_eq!(column(&[0.1; 3]).std_dev(0).unwrap(), 0.0);
        // Two observations have sample deviation |x - y| / sqrt(2).
        for (x, y) in [(1e12, 1e12 + 0.0001220703125), (1e-200, 2e-200), (-1e308, 1e308)] {
            let sd = column(&[x, y]).std_dev(0).unwrap();
            let expected = if x == -1e308 { 1e308 * 2f64.sqrt() } else { (y - x) / 2f64.sqrt() };
            assert!((sd / expected - 1.0).abs() < 1e-14, "{sd} vs {expected}");
        }
    }

    #[test]
    fn quantiles_stay_between_extreme_endpoints() {
        let s = column(&[f64::MAX, -f64::MAX]);
        assert_eq!(s.quantile(0, 0.0).unwrap(), -f64::MAX);
        assert_eq!(s.quantile(0, 0.5).unwrap(), 0.0);
        assert_eq!(s.quantile(0, 1.0).unwrap(), f64::MAX);
    }

    #[test]
    fn projection_lands_on_the_equalities() {
        // x0 + x1 + x2 = 3, x0 - x2 = 1, and a dependent row (their sum)
        let eq =
            vec![(vec![(0, 1.0), (1, 1.0), (2, 1.0)], 3.0), (vec![(0, 1.0), (2, -1.0)], 1.0), (vec![(0, 2.0), (1, 1.0)], 4.0)];
        let p = Projector::new(3, eq);
        assert_eq!(p.rows.len(), 2);
        let mut x = vec![10.0, -4.0, 7.0];
        p.project(&mut x);
        assert!(p.drift(&x) < 1e-14, "{x:?}");
        assert!((x[0] + x[1] + x[2] - 3.0).abs() < 1e-12 && (x[0] - x[2] - 1.0).abs() < 1e-12);
        // the nearest point: the move is orthogonal to the null space (1, -2, 1)
        let moved = [10.0 - x[0], -4.0 - x[1], 7.0 - x[2]];
        assert!((moved[0] - 2.0 * moved[1] + moved[2]).abs() < 1e-12);
    }

    #[test]
    fn random_numbers() {
        let mut a = Xoshiro256::new(7, 0);
        let mut b = Xoshiro256::new(7, 1);
        assert_ne!(a.next_u64(), b.next_u64());
        let mean = (0..10_000).map(|_| a.uniform()).sum::<f64>() / 10_000.0;
        assert!((mean - 0.5).abs() < 0.02);
        assert!((0..1000).all(|_| a.below(3) < 3));
    }
}
