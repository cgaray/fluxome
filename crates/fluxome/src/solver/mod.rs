//! LP solvers. A [`crate::FluxProblem`] solves its LP with a backend
//! implementing [`LpSolver`]:
//!
//! | [`Solver`] | Backend | Availability |
//! |---|---|---|
//! | `Feasible` (default) | [`FeasibleLp`], the pure-Rust [feasible](https://github.com/cgaray/feasible) | always |
//! | `Highs` | [HiGHS](https://highs.dev), through its C API | the `highs` cargo feature |
//! | `Glpk` | [GLPK](https://www.gnu.org/software/glpk/), through its C API (GPL) | the `glpk` cargo feature, with GLPK installed |
//!
//! Pick one per analysis (`model.fva().solver(Solver::Highs)`), per problem
//! ([`crate::FluxProblem::with_solver`]), or for the whole program
//! ([`set_default_solver`]). Any other LP solver can be plugged in by
//! implementing [`LpSolver`] and passing it to
//! [`crate::FluxProblem::with_backend`].

mod feasible_lp;
#[cfg(feature = "glpk")]
mod glpk;
#[cfg(feature = "highs")]
mod highs;

use std::any::Any;
use std::fmt;
use std::str::FromStr;
use std::sync::atomic::{AtomicU8, Ordering};
use std::time::Duration;

pub use feasible_lp::FeasibleLp;
#[cfg(feature = "glpk")]
pub use glpk::GlpkLp;
#[cfg(feature = "highs")]
pub use highs::HighsLp;

use crate::Error;
use crate::problem::Status;

/// The LP solvers fluxome ships with.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[non_exhaustive]
pub enum Solver {
    /// feasible, the pure-Rust simplex solver.
    #[default]
    Feasible,
    /// HiGHS; needs fluxome's `highs` feature.
    Highs,
    /// GLPK; needs fluxome's `glpk` feature and an installed GLPK.
    Glpk,
}

impl Solver {
    /// Every solver, available or not.
    pub const ALL: [Solver; 3] = [Solver::Feasible, Solver::Highs, Solver::Glpk];

    /// Whether this build of fluxome includes the solver.
    pub fn is_available(self) -> bool {
        match self {
            Solver::Feasible => true,
            Solver::Highs => cfg!(feature = "highs"),
            Solver::Glpk => cfg!(feature = "glpk"),
        }
    }

    /// The solvers this build includes.
    pub fn available() -> impl Iterator<Item = Solver> {
        Solver::ALL.into_iter().filter(|s| s.is_available())
    }

    pub fn name(self) -> &'static str {
        match self {
            Solver::Feasible => "feasible",
            Solver::Highs => "highs",
            Solver::Glpk => "glpk",
        }
    }

    /// An empty LP of this solver.
    pub fn backend(self) -> Result<Box<dyn LpSolver>, Error> {
        match self {
            Solver::Feasible => Ok(Box::new(FeasibleLp::new())),
            #[cfg(feature = "highs")]
            Solver::Highs => Ok(Box::new(HighsLp::new())),
            #[cfg(feature = "glpk")]
            Solver::Glpk => Ok(Box::new(GlpkLp::new())),
            #[allow(unreachable_patterns)]
            s => Err(Error::Solver(format!(
                "solver {s} isn't in this build of fluxome (enable the cargo feature \"{}\")",
                s.name()
            ))),
        }
    }
}

impl fmt::Display for Solver {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

impl FromStr for Solver {
    type Err = Error;

    fn from_str(s: &str) -> Result<Solver, Error> {
        Solver::ALL.into_iter().find(|v| v.name().eq_ignore_ascii_case(s)).ok_or_else(|| {
            let names: Vec<&str> = Solver::ALL.iter().map(|s| s.name()).collect();
            Error::Solver(format!("unknown solver {s:?} (expected one of: {})", names.join(", ")))
        })
    }
}

static DEFAULT: AtomicU8 = AtomicU8::new(0);

/// Makes `solver` the one used when none is given; an error if this build
/// doesn't include it.
pub fn set_default_solver(solver: Solver) -> Result<(), Error> {
    solver.backend()?;
    let i = Solver::ALL.iter().position(|&s| s == solver).expect("listed") as u8;
    DEFAULT.store(i, Ordering::Relaxed);
    Ok(())
}

/// The solver used when none is given: feasible unless
/// [`set_default_solver`] changed it.
pub fn default_solver() -> Solver {
    Solver::ALL[DEFAULT.load(Ordering::Relaxed) as usize]
}

/// The result of an optimal LP solve.
#[derive(Debug, Clone)]
pub struct LpSolution {
    pub objective: f64,
    /// Column values.
    pub values: Vec<f64>,
    /// Row duals: the change in the objective per unit increase of a row's
    /// active bound, in the problem's own sense. `None` if not available.
    pub row_duals: Option<Vec<f64>>,
    /// Column reduced costs, with the same convention as `row_duals`.
    pub reduced_costs: Option<Vec<f64>>,
    pub iterations: u64,
    /// Whether the solution is proven optimal. Only a MILP stopped at a
    /// limit with [`LpSolver::set_keep_incumbent`] returns `false`.
    pub optimal: bool,
}

/// An LP solver as fluxome uses it: an LP over columns and rows that can be
/// changed in place and re-solved.
///
/// Columns and rows are numbered from 0 in the order they're added. A
/// backend should keep its last optimal basis and start the next solve
/// from it: analyses re-solve the same LP many times after small changes.
/// It must stay valid across [`Clone`] (via [`LpSolver::boxed_clone`]),
/// since parallel analyses give each thread its own copy.
///
/// Bounds may be infinite. Duals follow one convention for every backend:
/// the sensitivity of the objective value to a bound, in the problem's
/// sense (so for a maximization a binding `<=` row has a nonnegative dual).
pub trait LpSolver: Send + Sync + fmt::Debug {
    /// A short name, e.g. `"feasible"`.
    fn name(&self) -> &'static str;
    fn boxed_clone(&self) -> Box<dyn LpSolver>;

    fn num_columns(&self) -> usize;
    fn num_rows(&self) -> usize;
    /// Adds a column and returns its index.
    fn add_column(&mut self, lower: f64, upper: f64, objective: f64) -> usize;
    /// Adds the row `lower <= sum c x[j] <= upper` over `(j, c)` terms and
    /// returns its index.
    fn add_row(&mut self, terms: &[(usize, f64)], lower: f64, upper: f64) -> usize;
    fn column_bounds(&self, column: usize) -> (f64, f64);
    fn set_column_bounds(&mut self, column: usize, lower: f64, upper: f64);
    fn set_row_bounds(&mut self, row: usize, lower: f64, upper: f64);
    /// Replaces the objective: `(column, coefficient)` terms, all other
    /// columns 0.
    fn set_objective(&mut self, terms: &[(usize, f64)], maximize: bool);
    /// The objective's nonzero `(column, coefficient)` terms.
    fn objective(&self) -> Vec<(usize, f64)>;
    fn maximizing(&self) -> bool;
    /// Makes a column integer (a MILP) or continuous again. Solves of a
    /// MILP report no duals.
    fn set_integer(&mut self, column: usize, integer: bool);

    /// Solves; an error with [`Error::NotOptimal`] if there is no optimum.
    fn solve(&mut self) -> Result<LpSolution, Error>;
    /// Forgets any stored basis, so the next solve starts cold.
    fn clear_basis(&mut self);
    /// Threads one solve may use; 0 lets the solver decide.
    fn set_threads(&mut self, threads: usize);
    fn set_time_limit(&mut self, limit: Option<Duration>);
    /// When a MILP stops at a limit with a feasible solution, return that
    /// solution (marked not optimal) instead of an error. Backends without
    /// incumbents can ignore this.
    fn set_keep_incumbent(&mut self, _keep: bool) {}
    /// A known solution to start the next MILP search from, as sparse
    /// `(column, value)` pairs; at least the integer columns should be
    /// given, and the solver completes the rest. Empty clears it. Backends
    /// without MIP starts can ignore this.
    fn set_mip_start(&mut self, _start: &[(usize, f64)]) {}

    /// For backend-specific settings; see [`crate::FluxProblem::backend_mut`].
    fn as_any_mut(&mut self) -> &mut dyn Any;
}

impl Clone for Box<dyn LpSolver> {
    fn clone(&self) -> Self {
        self.boxed_clone()
    }
}

pub(crate) fn not_optimal(status: Status) -> Error {
    Error::NotOptimal(status)
}

// Both native backends require unique column indices.
#[cfg(any(feature = "highs", feature = "glpk"))]
fn merged_terms(terms: &[(usize, f64)]) -> Vec<(usize, f64)> {
    crate::model::normalize(terms, "LP", "terms").expect("LP coefficients must have finite sums")
}
