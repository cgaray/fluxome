//! Constraint-based metabolic modeling on the pure-Rust [`feasible`] LP/MILP
//! solver.
//!
//! ```no_run
//! let model = fluxome::read("e_coli_core.xml")?;
//! let sol = model.fba()?;
//! println!("growth {:.3} /h, glucose uptake {}", sol.objective, sol["EX_glc__D_e"]);
//!
//! let ranges = model.fva().fraction(0.9).reactions(["PGI", "PFK"]).run()?;
//! for (id, min, max) in ranges.iter() {
//!     println!("{id} [{min:.2}, {max:.2}]");
//! }
//!
//! let deletions = model.deletions().run()?;
//! for d in deletions.lethal(0.01) {
//!     println!("{d} is essential");
//! }
//!
//! let samples = model.sample(1000).fraction(0.9).run()?;
//! println!("PGI {:.2} ± {:.2}", samples.mean("PGI")?, samples.std_dev("PGI")?);
//! # Ok::<(), fluxome::Error>(())
//! ```
//!
//! - [`Model`]: metabolites, reactions, genes, rules and constraints. Build
//!   one in code with [`Model::reaction`]: `m.reaction("PGK", "3pg + atp <=> 13dpg + adp")?`.
//! - [`io`]: COBRA JSON, SBML (read Level 2 COBRA notes and Level 3
//!   fbc v1–v3; write Level 3 fbc) and COBRA Toolbox MATLAB files; [`read`]
//!   and [`write()`] pick one by file extension.
//! - Analyses are methods of [`Model`]: [`Model::fba`], [`Model::pfba`],
//!   [`Model::fva`], [`Model::deletions`], [`Model::sample`],
//!   [`Model::envelope`], [`Model::phase_plane`], [`Model::minimal_medium`].
//! - [`expression`]: gene expression data, and E-Flux ([`Model::eflux`]),
//!   GIMME ([`Model::gimme`]) and iMAT ([`Model::imat`]).
//! - [`FluxProblem`]: the LP kept between solves, to change bounds or the
//!   objective and re-solve from the last basis.
//!
//! Everything that names a reaction, metabolite, gene or constraint takes its
//! id or its index ([`Key`]), and an unknown id's error suggests the closest
//! one.

pub mod analysis;
mod build;
pub mod check;
pub mod community;
mod error;
pub mod expression;
pub mod formula;
pub mod gpr;
mod ids;
pub mod io;
mod model;
mod problem;
pub mod solver;

pub use analysis::deletions::{Deletion, DeletionResult, Deletions};
pub use analysis::envelope::{Envelope, EnvelopePoint, EnvelopeResult, PhasePlane, PhasePlaneResult, PhasePoint};
pub use analysis::fva::{Fva, FvaResult};
pub use analysis::medium::{Medium, MinimalMedium};
pub use analysis::pfba::Pfba;
pub use analysis::sampling::{Sampler, Samples};
pub use analysis::summary::{Exchange, FluxSummary};
pub use build::ReactionMut;
pub use check::{Check, Finding, QualityReport, Verdict};
pub use community::{Community, CommunityGrowth};
pub use error::Error;
pub use expression::eflux::{Eflux, Normalize};
pub use expression::gimme::{Gimme, GimmeResult};
pub use expression::imat::{Imat, ImatResult};
pub use expression::{Coverage, Expression};
pub use feasible::IntoBounds;
pub use ids::{Ids, Key};
pub use io::{read, write};
pub use model::{Annotation, Compartment, Constraint, Gene, Metabolite, Model, Note, Notes, Reaction};
pub use problem::{Column, FluxProblem, Row, Solution, Status};
pub use solver::Solver;

pub type Result<T, E = Error> = std::result::Result<T, E>;
