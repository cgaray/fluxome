//! Writing reactions as equations: `m.reaction("PGK", "3pg + atp <=> 13dpg + adp")`.
//!
//! - **Arrows** set the direction, and with it the default bounds: `->`
//!   (also `-->`, `=>`) forward only, `[0, 1000]`; `<-` (`<--`, `<=`)
//!   backward only, `[-1000, 0]`; `<=>` (`<->`, `<==>`) both, `[-1000, 1000]`.
//! - **Terms** are joined by ` + ` and may start with a coefficient: `2 h2o`.
//!   A side may be empty: `-> glc__D_e` is an uptake, `biomass ->` a sink.
//! - **Metabolites** are looked up by the name as written. `glc__D[e]` names
//!   `glc__D_e` in compartment `e` (the BiGG convention) unless the model has
//!   a metabolite with the id `glc__D[e]`, as COBRA Toolbox and RAVEN models
//!   do. Metabolites the model doesn't have are added; a plain id gets its
//!   compartment from a `_x` suffix naming a known compartment, if any.

use feasible::IntoBounds;

use crate::ids::Key;
use crate::model::{check_bounds, check_finite, combined};
use crate::{Compartment, Error, Metabolite, Model, Reaction};

#[derive(Debug, Clone, Copy, PartialEq)]
enum Direction {
    Forward,
    Backward,
    Both,
}

/// Arrows, longest first so that `<=>` isn't read as `<=`.
const ARROWS: [(&str, Direction); 9] = [
    ("<==>", Direction::Both),
    ("<=>", Direction::Both),
    ("<->", Direction::Both),
    ("-->", Direction::Forward),
    ("<--", Direction::Backward),
    ("->", Direction::Forward),
    ("=>", Direction::Forward),
    ("<-", Direction::Backward),
    ("<=", Direction::Backward),
];

/// A term of an equation: the metabolite as written (`atp[c]`), the BiGG id
/// and compartment it stands for if written with a bracket (`atp_c`, `c`),
/// and its coefficient, negative for substrates.
struct Term {
    written: String,
    bigg: Option<(String, String)>,
    coefficient: f64,
}

struct Equation {
    terms: Vec<Term>,
    direction: Direction,
}

fn parse(equation: &str) -> Result<Equation, String> {
    let (at, arrow, direction) = ARROWS
        .iter()
        .filter_map(|&(a, d)| equation.find(a).map(|at| (at, a, d)))
        .min_by_key(|&(at, a, _)| (at, std::cmp::Reverse(a.len())))
        .ok_or("no arrow (->, <-, <=>)")?;
    let (lhs, rhs) = (&equation[..at], &equation[at + arrow.len()..]);
    if ARROWS.iter().any(|(a, _)| rhs.contains(a)) {
        return Err("more than one arrow".into());
    }
    let mut terms = Vec::new();
    for (side, sign) in [(lhs, -1.0), (rhs, 1.0)] {
        let side = side.trim();
        if side.is_empty() {
            continue;
        }
        for term in side.split(" + ") {
            let words: Vec<&str> = term.split_whitespace().collect();
            let (coef, name) = match words.as_slice() {
                [name] => (1.0, *name),
                [c, name] => match c.parse::<f64>() {
                    Ok(c) if c.is_finite() && c > 0.0 => (c, *name),
                    _ => return Err(format!("bad coefficient {c:?}")),
                },
                [] => return Err("empty term".into()),
                _ => return Err(format!("can't read term {:?}", term.trim())),
            };
            let bigg = match name.strip_suffix(']').and_then(|n| n.rsplit_once('[')) {
                Some((base, c)) if !base.is_empty() && !c.is_empty() => Some((format!("{base}_{c}"), c.to_string())),
                _ => None,
            };
            terms.push(Term { written: name.to_string(), bigg, coefficient: sign * coef });
        }
    }
    Ok(Equation { terms, direction })
}

impl Model {
    /// Adds a reaction written as an equation and returns a handle to set
    /// its bounds, rule and other properties:
    ///
    /// ```
    /// let mut m = fluxome::Model::new("toy");
    /// m.reaction("uptake", "-> A")?.upper(10.0);
    /// m.reaction("convert", "2 A <=> B")?.rule("g1 or g2")?;
    /// m.reaction("export", "B ->")?;
    /// m.maximize("export")?;
    /// assert!((m.fba()?.objective - 5.0).abs() < 1e-9);
    /// # Ok::<(), fluxome::Error>(())
    /// ```
    pub fn reaction(&mut self, id: &str, equation: &str) -> Result<ReactionMut<'_>, Error> {
        let eq = parse(equation).map_err(|message| Error::Equation { equation: equation.into(), message })?;
        // fail before adding metabolites, so a failed call changes nothing
        if self.reaction_index(id).is_some() {
            return Err(Error::Model(format!("duplicate reaction {id:?}")));
        }
        // Combine aliases before inserting anything. Two finite coefficients
        // can still overflow when they refer to the same new item.
        let mut terms = indexmap::IndexMap::with_capacity(eq.terms.len());
        for Term { written, bigg, coefficient: coef } in eq.terms {
            // the id as written first: `x[c]` is an id in COBRA Toolbox and
            // RAVEN models, and rewriting it would add a disconnected `x_c`
            let (met, compartment) = match bigg {
                Some((id, c)) if self.metabolite_index(&written).is_none() => (id, Some(c)),
                _ => (written, None),
            };
            terms.entry(met).or_insert_with(|| (compartment, Vec::new())).1.push(coef);
        }
        let terms = terms
            .into_iter()
            .map(|(met, (compartment, values))| Ok((met, compartment, combined(values, "reaction", id)?)))
            .collect::<Result<Vec<_>, Error>>()?;
        let mut metabolites = Vec::with_capacity(terms.len());
        for (met, compartment, coef) in terms {
            let i = match self.metabolite_index(&met) {
                Some(i) => i,
                None => {
                    let compartment = compartment.unwrap_or_else(|| self.compartment_of(&met));
                    if !compartment.is_empty() && !self.compartments.iter().any(|c| c.id == compartment) {
                        self.compartments.push(Compartment { id: compartment.clone(), name: String::new() });
                    }
                    self.add_metabolite(Metabolite { id: met, compartment, ..Default::default() })?
                }
            };
            metabolites.push((i, coef));
        }
        let (lower_bound, upper_bound) = match eq.direction {
            Direction::Forward => (0.0, 1000.0),
            Direction::Backward => (-1000.0, 0.0),
            Direction::Both => (-1000.0, 1000.0),
        };
        let j = self.add_reaction(Reaction { id: id.into(), metabolites, lower_bound, upper_bound, ..Default::default() })?;
        Ok(ReactionMut { model: self, j })
    }

    /// A handle to change an existing reaction's properties.
    pub fn reaction_mut(&mut self, reaction: impl Key) -> Result<ReactionMut<'_>, Error> {
        let j = self.require_reaction(reaction)?;
        Ok(ReactionMut { model: self, j })
    }

    /// The compartment a new metabolite `id` belongs to, from a `_x` suffix
    /// naming a known compartment.
    fn compartment_of(&self, id: &str) -> String {
        id.rsplit_once('_')
            .map(|(_, c)| c)
            .filter(|c| self.compartments.iter().any(|k| k.id == *c))
            .unwrap_or_default()
            .to_string()
    }

    /// The reaction as an equation, e.g. `"3pg_c + atp_c <=> 13dpg_c + adp_c"`.
    pub fn equation(&self, reaction: impl Key) -> Result<String, Error> {
        let r = &self.reactions[self.require_reaction(reaction)?];
        let side = |sign: f64| {
            r.metabolites
                .iter()
                .filter(|(_, c)| c * sign > 0.0)
                .map(|&(i, c)| {
                    let id = &self.metabolites[i].id;
                    if c.abs() == 1.0 { id.clone() } else { format!("{} {id}", c.abs()) }
                })
                .collect::<Vec<_>>()
                .join(" + ")
        };
        let arrow = match (r.lower_bound < 0.0, r.upper_bound > 0.0) {
            (true, true) => "<=>",
            (true, false) => "<-",
            _ => "->",
        };
        Ok(format!("{} {arrow} {}", side(-1.0), side(1.0)).trim().to_string())
    }
}

/// A reaction being set up; see [`Model::reaction`]. Each method returns the
/// handle, so calls chain.
pub struct ReactionMut<'a> {
    model: &'a mut Model,
    j: usize,
}

impl ReactionMut<'_> {
    /// The reaction's index.
    pub fn index(&self) -> usize {
        self.j
    }

    fn reaction(&mut self) -> &mut Reaction {
        &mut self.model.reactions[self.j]
    }

    /// Sets the flux bounds: `0.0..=10.0`, `..=5.0`, `-1000.0..`, a single
    /// value (fixed), or a `(lower, upper)` pair.
    ///
    /// # Panics
    ///
    /// If the bounds are NaN or `lower > upper`.
    pub fn bounds(mut self, bounds: impl IntoBounds) -> Self {
        let (lower, upper) = bounds.into_bounds();
        let r = self.reaction();
        if let Err(e) = check_bounds("reaction", &r.id, lower, upper) {
            panic!("{e}");
        }
        (r.lower_bound, r.upper_bound) = (lower, upper);
        self
    }

    /// Sets the lower bound, keeping the upper one.
    pub fn lower(mut self, lower: f64) -> Self {
        let upper = self.reaction().upper_bound;
        self.bounds((lower, upper))
    }

    /// Sets the upper bound, keeping the lower one.
    pub fn upper(mut self, upper: f64) -> Self {
        let lower = self.reaction().lower_bound;
        self.bounds((lower, upper))
    }

    pub fn name(mut self, name: impl Into<String>) -> Self {
        self.reaction().name = name.into();
        self
    }

    pub fn subsystem(mut self, subsystem: impl Into<String>) -> Self {
        self.reaction().subsystem = subsystem.into();
        self
    }

    /// Sets the reaction's objective coefficient (the rest of the objective
    /// is kept).
    ///
    /// # Panics
    ///
    /// If the coefficient is NaN or infinite.
    pub fn objective(mut self, coefficient: f64) -> Self {
        let r = self.reaction();
        if let Err(e) = check_finite("reaction", &r.id, "objective coefficient", coefficient) {
            panic!("{e}");
        }
        r.objective_coefficient = coefficient;
        self
    }

    /// Sets the gene rule, e.g. `"g1 or (g2 and g3)"`.
    pub fn rule(self, rule: &str) -> Result<Self, Error> {
        self.model.set_gene_rule(self.j, rule)?;
        Ok(self)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn equations() {
        let mut m = Model::new("t");
        m.compartments.push(Compartment { id: "c".into(), name: "cytosol".into() });
        let j = m.reaction("PGK", "3pg_c + atp[c] <=> 13dpg_c + adp_c").unwrap().index();
        let r = &m.reactions[j];
        assert_eq!((r.lower_bound, r.upper_bound), (-1000.0, 1000.0));
        assert_eq!(
            m.metabolites.iter().map(|x| (x.id.as_str(), x.compartment.as_str())).collect::<Vec<_>>(),
            [("3pg_c", "c"), ("atp_c", "c"), ("13dpg_c", "c"), ("adp_c", "c")]
        );
        assert_eq!(m.equation("PGK").unwrap(), "3pg_c + atp_c <=> 13dpg_c + adp_c");

        m.reaction("ATPM", "atp_c + h2o[c] -> adp_c + h_c + pi_c").unwrap().bounds(8.39..=1000.0);
        assert_eq!(m.reactions[1].lower_bound, 8.39);
        m.reaction("up", "-> 2 glc[e]").unwrap();
        assert_eq!(m.reactions[2].metabolites, vec![(m.metabolite_index("glc_e").unwrap(), 2.0)]);
        assert_eq!(m.equation("up").unwrap(), "-> 2 glc_e");
        assert!(m.compartments.iter().any(|c| c.id == "e"));
        m.reaction("back", "A <- B").unwrap();
        assert_eq!((m.reactions[3].lower_bound, m.reactions[3].upper_bound), (-1000.0, 0.0));
        // a metabolite on both sides cancels
        m.reaction("cancel", "X + Y -> X + Z").unwrap();
        assert_eq!(m.reactions[4].metabolites.len(), 2);

        for bad in ["A + B", "A -> B -> C", "0 A -> B", "two A -> B", "A B C -> D", "A + -> B"] {
            assert!(matches!(m.reaction("bad", bad), Err(Error::Equation { .. })), "{bad}");
        }
        assert!(m.reaction("PGK", "A -> B").is_err());

        // a model whose ids contain brackets (COBRA Toolbox, RAVEN): `x[c]`
        // is that metabolite, not a new `x_c` (#47)
        let mut m = Model::new("t");
        m.compartments.push(Compartment { id: "c".into(), name: String::new() });
        let pool =
            m.add_metabolite(Metabolite { id: "tmha_pool[c]".into(), compartment: "c".into(), ..Default::default() }).unwrap();
        let j = m.reaction("DM_X", "tmha_pool[c] ->").unwrap().index();
        assert_eq!(m.reactions[j].metabolites, vec![(pool, -1.0)]);
        assert_eq!(m.num_metabolites(), 1);
        // without such a metabolite, the BiGG reading still applies
        let j = m.reaction("DM_Y", "glc[c] ->").unwrap().index();
        assert_eq!(m.metabolites[m.reactions[j].metabolites[0].0].id, "glc_c");
    }
}
