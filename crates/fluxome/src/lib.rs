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
//! # Models
//!
//! A [`Model`] keeps its metabolites, reactions, genes, compartments and
//! extra constraints in lists: read them with [`Model::reactions`] and the
//! like, change their fields through [`Model::reactions_mut`] (or
//! [`Model::set_bounds`]), and add or remove them with methods, which keep
//! the id lookups and the indices that refer to them right.
//!
//! - [`Model::reaction`] adds a reaction from its equation, with `->`, `<-` or
//!   `<=>`, coefficients and `atp[c]` compartments, adding any metabolite it
//!   doesn't know. It returns a [`ReactionMut`] for chaining bounds, a gene
//!   rule, a name and so on:
//!   ```
//!   let mut toy = fluxome::Model::new("toy");
//!   toy.reaction("uptake", "-> A")?.upper(10.0);
//!   toy.reaction("convert", "2 A <=> B")?.rule("g1 or g2")?;
//!   toy.reaction("export", "B ->")?;
//!   toy.maximize("export")?;
//!   assert!((toy.fba()?.objective - 5.0).abs() < 1e-9);
//!   # Ok::<(), fluxome::Error>(())
//!   ```
//! - [`Model::constrain`] adds a linear constraint beyond the mass balances.
//! - Gene rules are [`gpr::Gpr`] trees over gene indices.
//! - Everything that names a reaction, metabolite, gene or constraint takes
//!   its id or its index ([`Key`]). An unknown id is [`Error::NotFound`],
//!   which suggests the closest id.
//!
//! # Files
//!
//! [`read`] and [`write()`] pick the format by file extension; a `.gz`
//! suffix is read and written gzipped. See [`io`] for each format.
//!
//! - **COBRA JSON**, read and write, in the file's order. Extra constraints
//!   are an extension: a top-level `constraints` list, left out when empty.
//! - **SBML**: reads Level 2 COBRA notes and Level 3 fbc v1–v3 (bounds, gene
//!   products, objectives, user constraints) with groups as subsystems.
//!   Writes Level 3 fbc v2 as cobrapy does (v3 when the model has
//!   constraints), with groups, annotations, notes and SBO terms. Ids are
//!   cleaned up as cobrapy does (`R_`, `M_`, `G_` prefixes and `__NN__`
//!   escapes); an id that would collide keeps its original form, with a
//!   warning.
//! - **COBRA Toolbox MATLAB** files (`.mat` v5–v7, not v7.3/HDF5), read and
//!   write, in pure Rust: the model struct's fields, annotations, and
//!   coupling constraints (`C`, `d`, `dsense`). `atp[c]` ids become `atp_c`.
//!
//! # Analyses
//!
//! Analyses are methods of [`Model`]. Apart from [`Model::fba`], each returns
//! a builder, configured with its methods and started with `.run()`, e.g.
//! `model.fva().fraction(0.9).run()?`.
//!
//! - **Optima:** [`Model::fba`], [`Model::pfba`], [`Model::geometric_fba`],
//!   [`Model::remove_loops`], and [`Model::summary`] of the exchanges.
//! - **Ranges and samples:** [`Model::fva`] (also loopless), [`Model::sample`]
//!   (OptGP).
//! - **Knockouts:** [`Model::deletions`] of genes or reactions, singly or in
//!   pairs, by FBA, MOMA or ROOM; [`Model::moma`] and [`Model::room`] against
//!   a reference flux distribution; [`Model::optknock`].
//! - **Media and envelopes:** [`Model::minimal_medium`],
//!   [`Model::envelope`], [`Model::phase_plane`], [`Model::dfba`].
//! - **Gene expression** ([`Expression`]): [`Model::eflux`],
//!   [`Model::gimme`], [`Model::imat`].
//! - **Reconstruction:** [`Model::gapfill`], [`Model::fastcc`],
//!   [`Model::fastcore`], and [`Model::check`], a memote-style quality
//!   report (mass and charge balance, stoichiometric consistency,
//!   energy-generating cycles, blocked reactions and dead ends).
//! - **Communities:** [`Community::steadycom`].
//!
//! FVA, deletions, sampling and the other analyses that solve many LPs run in
//! parallel on every core. An objective cutoff such as FVA's `fraction`
//! relaxes the optimum by a relative 1e-9, so that a fraction of 1 stays
//! feasible.
//!
//! # Solvers and the LP
//!
//! LPs are solved with [`feasible`] by default, or with HiGHS or GLPK when
//! fluxome is built with the `highs` or `glpk` feature; see [`Solver`] and
//! [`solver::set_default_solver`].
//!
//! [`FluxProblem`] ([`Model::problem`]) is the LP kept between solves, to
//! change bounds or the objective and re-solve from the last basis. Its rows
//! are the mass balances followed by the constraints, and its columns are the
//! reactions followed by any added columns. Adding a row or a column
//! discards the basis.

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
pub mod progress;
pub mod solver;
mod stats;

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
pub use model::{Annotation, Compartment, Constraint, Gene, Identified, ItemsMut, Metabolite, Model, Note, Notes, Reaction};
pub use problem::{Column, FluxProblem, Row, Solution, Status};
pub use solver::Solver;

pub type Result<T, E = Error> = std::result::Result<T, E>;
