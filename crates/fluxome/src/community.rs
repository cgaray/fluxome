//! Microbial communities: several models sharing one environment, solved
//! with SteadyCom (Chan, Simons & Maranas 2017).
//!
//! ```no_run
//! # fn main() -> fluxome::Result<()> {
//! let a = fluxome::read("species_a.json")?;
//! let b = fluxome::read("species_b.json")?;
//! let community = fluxome::Community::new([("a", &a), ("b", &b)])?;
//! let result = community.steadycom().run()?;
//! println!("community growth {:.3}/h", result.growth);
//! for (name, abundance) in &result.abundances {
//!     println!("  {name}: {:.1}%", 100.0 * abundance);
//! }
//! # Ok(())
//! # }
//! ```
//!
//! ## The joint model
//!
//! [`Community::new`] builds one model from the members:
//! - Each member's reactions and metabolites are prefixed with its name
//!   (`a__PGK`), except metabolites in the external compartment `e`, which
//!   all members share.
//! - The members' own exchange reactions are replaced by one community
//!   exchange per shared metabolite. Its bounds are the loosest of the
//!   members' (`EX_glc__D_e` takes up as much glucose as any member could).
//!   [`Community::model_mut`] can change the medium.
//!
//! ## SteadyCom
//!
//! At steady state every member grows at the community's rate `mu`.
//! - **Variables:** member `k` has abundance `X_k` (fraction of the
//!   biomass, summing to 1) and fluxes per community biomass
//!   `V_k = X_k v_k`.
//! - **Constraints:**
//!   - its bounds become `lb X_k <= V_k <= ub X_k`;
//!   - its biomass flux `V_bio,k = mu X_k`.
//! - **Feasibility:** for a fixed `mu` that is an LP. The community can grow
//!   at `mu` when the abundances can sum to 1.
//! - **Search:** bisection on `mu` finds the maximal community growth rate.

use crate::analysis::problem_for;
use crate::{Error, FluxProblem, Metabolite, Model, Reaction, Solver};

/// A community of models sharing their external compartment `e`.
#[derive(Debug, Clone)]
pub struct Community {
    model: Model,
    members: Vec<Member>,
}

#[derive(Debug, Clone)]
struct Member {
    name: String,
    /// Reaction indices of this member in the joint model.
    reactions: Vec<usize>,
    /// Its biomass (objective) reaction in the joint model.
    biomass: usize,
}

impl Community {
    /// Joins the models, each under a name used as an id prefix. Each must
    /// have a single objective reaction, its biomass.
    pub fn new<'a>(members: impl IntoIterator<Item = (&'a str, &'a Model)>) -> Result<Community, Error> {
        let mut joint = Model::new("community");
        let mut out = Vec::new();
        let mut exchanges: Vec<(String, f64, f64)> = Vec::new();
        let mut seen = std::collections::HashSet::new();
        for (name, m) in members {
            if name.is_empty() || name.contains("__") {
                return Err(Error::Model(format!("member name {name:?} must be nonempty and without \"__\"")));
            }
            if !seen.insert(name) {
                return Err(Error::Model(format!("member name {name:?} is used twice")));
            }
            let objective: Vec<usize> = (0..m.num_reactions()).filter(|&j| m.reactions[j].objective_coefficient != 0.0).collect();
            let [biomass] = objective[..] else {
                return Err(Error::Model(format!("member {name:?} needs exactly one objective reaction (its biomass)")));
            };
            // metabolites: external ones shared, the others prefixed
            let mut index = Vec::with_capacity(m.num_metabolites());
            for met in &m.metabolites {
                let shared = met.compartment == "e";
                let id = if shared { met.id.clone() } else { format!("{name}__{}", met.id) };
                let i = match joint.metabolite_index(&id) {
                    Some(i) => i,
                    None => joint.add_metabolite(Metabolite { id, ..met.clone() })?,
                };
                index.push(i);
            }
            let mut reactions = Vec::new();
            let mut joint_biomass = usize::MAX;
            for (j, r) in m.reactions.iter().enumerate() {
                // a member's exchange becomes a community exchange
                if let [(i, c)] = r.metabolites[..]
                    && m.metabolites[i].compartment == "e"
                {
                    // in the `met <=>` orientation
                    let (lb, ub) = if c < 0.0 { (r.lower_bound, r.upper_bound) } else { (-r.upper_bound, -r.lower_bound) };
                    let id = m.metabolites[i].id.clone();
                    match exchanges.iter_mut().find(|e| e.0 == id) {
                        Some(e) => {
                            e.1 = e.1.min(lb);
                            e.2 = e.2.max(ub);
                        }
                        None => exchanges.push((id, lb, ub)),
                    }
                    continue;
                }
                let reaction = Reaction {
                    id: format!("{name}__{}", r.id),
                    metabolites: r.metabolites.iter().map(|&(i, c)| (index[i], c)).collect(),
                    objective_coefficient: 0.0,
                    gpr: None,
                    ..r.clone()
                };
                let k = joint.add_reaction(reaction)?;
                if j == biomass {
                    joint_biomass = k;
                }
                reactions.push(k);
            }
            out.push(Member { name: name.to_string(), reactions, biomass: joint_biomass });
        }
        if out.len() < 2 {
            return Err(Error::Model("a community needs at least two members".into()));
        }
        for (id, lb, ub) in exchanges {
            let i = joint.metabolite_index(&id).expect("added with its member");
            let reaction = Reaction {
                id: format!("EX_{id}"),
                metabolites: vec![(i, -1.0)],
                lower_bound: lb,
                upper_bound: ub,
                ..Default::default()
            };
            joint.add_reaction(reaction)?;
        }
        Ok(Community { model: joint, members: out })
    }

    /// The joint model.
    pub fn model(&self) -> &Model {
        &self.model
    }

    /// The joint model, e.g. to change the medium. Don't add or remove
    /// reactions.
    pub fn model_mut(&mut self) -> &mut Model {
        &mut self.model
    }

    /// The members' names, in order.
    pub fn members(&self) -> impl Iterator<Item = &str> {
        self.members.iter().map(|m| m.name.as_str())
    }

    /// SteadyCom: the maximal growth rate at which every member grows at
    /// steady state, with the members' abundances.
    pub fn steadycom(&self) -> SteadyCom<'_> {
        SteadyCom { community: self, tolerance: 1e-6, solver: None }
    }
}

/// SteadyCom of a community; see [`Community::steadycom`].
#[must_use = "call .run() to solve"]
pub struct SteadyCom<'a> {
    community: &'a Community,
    tolerance: f64,
    solver: Option<Solver>,
}

/// The result of SteadyCom.
#[derive(Debug, Clone, PartialEq)]
pub struct CommunityGrowth {
    /// The community growth rate (1/h).
    pub growth: f64,
    /// `(member, fraction of the biomass)`, summing to 1.
    pub abundances: Vec<(String, f64)>,
    /// Fluxes of the joint model per gram of community biomass, in its
    /// reaction order; a member's own specific rates are these divided by
    /// its abundance.
    pub fluxes: Vec<f64>,
}

impl SteadyCom<'_> {
    /// Absolute tolerance of the growth rate (default 1e-6).
    pub fn tolerance(mut self, tolerance: f64) -> Self {
        self.tolerance = tolerance;
        self
    }

    /// Solve with this solver instead of the default.
    pub fn solver(mut self, solver: Solver) -> Self {
        self.solver = Some(solver);
        self
    }

    pub fn run(self) -> Result<CommunityGrowth, Error> {
        let c = self.community;
        // an upper bound on mu: the fastest member alone, with every shared
        // metabolite freely available (a relaxation of what the others and
        // the medium can supply)
        let mut hi: f64 = 0.0;
        let exchanges: Vec<usize> = (0..c.model.num_reactions()).filter(|&j| c.model.reactions[j].is_boundary()).collect();
        for member in &c.members {
            let mut alone = problem_for(&c.model, self.solver)?;
            for other in c.members.iter().filter(|o| o.name != member.name) {
                for &j in &other.reactions {
                    alone.set_column_bounds(j, 0.0, 0.0);
                }
            }
            for &j in &exchanges {
                let (lb, ub) = alone.column_bounds(j);
                alone.set_column_bounds(j, lb.min(-1000.0), ub.max(1000.0));
            }
            alone.set_column_objective(&[(member.biomass, 1.0)], true);
            match alone.optimize() {
                Ok(z) => hi = hi.max(z),
                // unbounded alone: fall back to the biomass bounds below
                Err(e) if e.is_unbounded() => {
                    hi = f64::INFINITY;
                    break;
                }
                Err(_) => {}
            }
        }
        if !(hi > 0.0 && hi.is_finite()) {
            hi = c.members.iter().map(|m| c.model.reactions[m.biomass].upper_bound).fold(0.0, f64::max).min(1e3);
        }
        let mut lo = 0.0;
        let mut best = self.feasible(0.0)?.ok_or_else(|| Error::Model("the community can't reach steady state".into()))?;
        if let Some(sol) = self.feasible(hi)? {
            lo = hi;
            best = sol;
        }
        while hi - lo > self.tolerance {
            let mid = 0.5 * (lo + hi);
            match self.feasible(mid)? {
                Some(sol) => {
                    lo = mid;
                    best = sol;
                }
                None => hi = mid,
            }
        }
        let n = c.model.num_reactions();
        let abundances = c.members.iter().zip(&best[n..]).map(|(m, &x)| (m.name.clone(), x)).collect();
        Ok(CommunityGrowth { growth: lo, abundances, fluxes: best[..n].to_vec() })
    }

    /// The LP for growth rate `mu`: maximize the total abundance; feasible
    /// when it reaches 1. Returns the fluxes, then the abundances, scaled to
    /// a total abundance of 1.
    fn feasible(&self, mu: f64) -> Result<Option<Vec<f64>>, Error> {
        let c = self.community;
        let mut p: FluxProblem = problem_for(&c.model, self.solver)?;
        let mut xs = Vec::new();
        for member in &c.members {
            let x = p.add_column(0.0..=1.0, 0.0).index();
            for &j in &member.reactions {
                let (lb, ub) = p.column_bounds(j);
                p.set_column_bounds(j, f64::NEG_INFINITY, f64::INFINITY);
                // lb X <= V <= ub X, for finite bounds
                if ub.is_finite() {
                    p.add_row(&[(j, 1.0), (x, -ub)], ..=0.0);
                }
                if lb.is_finite() {
                    p.add_row(&[(j, 1.0), (x, -lb)], 0.0..);
                }
            }
            // V_biomass = mu X
            p.add_row(&[(member.biomass, 1.0), (x, -mu)], 0.0);
            xs.push(x);
        }
        let total: Vec<(usize, f64)> = xs.iter().map(|&x| (x, 1.0)).collect();
        p.add_row(&total, ..=1.0);
        p.set_column_objective(&total, true);
        let sol = match p.solve() {
            Ok(s) => s,
            Err(e) if e.is_infeasible() => return Ok(None),
            Err(e) => return Err(e),
        };
        if sol.objective < 1.0 - 1e-7 {
            return Ok(None);
        }
        let n = c.model.num_reactions();
        let mut out = sol.values[..n].to_vec();
        out.extend(xs.iter().map(|&x| sol.values[x]));
        Ok(Some(out))
    }
}
