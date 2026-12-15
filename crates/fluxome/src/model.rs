//! The metabolic model: metabolites, reactions with sparse stoichiometry and
//! flux bounds, genes and gene-reaction rules.
//!
//! Entities are stored in vectors and referred to by index. Ids are unique,
//! and every method that names an entity takes an id or an index (see
//! [`Key`]). Bounds of ±1000 are the COBRA convention for "unbounded" but
//! are kept as written.

use std::collections::BTreeMap;

use feasible::IntoBounds;

use crate::Error;
use crate::gpr::{Expr, Gpr};
use crate::ids::{Ids, Key};

/// Cross-references by namespace, e.g. `"kegg.compound" => ["C00031"]`.
pub type Annotation = BTreeMap<String, Vec<String>>;

/// A note's value, as cobrapy keeps notes: text, or a list of texts such as
/// BiGG's `original_bigg_ids`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Note {
    Text(String),
    List(Vec<String>),
}

/// Free-form notes by key, kept through COBRA JSON and SBML.
pub type Notes = BTreeMap<String, Note>;

#[derive(Debug, Clone, Default, PartialEq)]
pub struct Metabolite {
    pub id: String,
    pub name: String,
    pub compartment: String,
    pub formula: Option<String>,
    pub charge: Option<i32>,
    pub annotation: Annotation,
    pub notes: Notes,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct Reaction {
    pub id: String,
    pub name: String,
    /// `(metabolite index, coefficient)`, negative for substrates, without
    /// zeros or repeated metabolites.
    pub metabolites: Vec<(usize, f64)>,
    pub lower_bound: f64,
    pub upper_bound: f64,
    pub objective_coefficient: f64,
    pub gpr: Option<Gpr>,
    pub subsystem: String,
    pub annotation: Annotation,
    pub notes: Notes,
}

impl Reaction {
    pub fn is_reversible(&self) -> bool {
        self.lower_bound < 0.0 && self.upper_bound > 0.0
    }

    /// A reaction with a single metabolite: an exchange, demand or sink.
    pub fn is_boundary(&self) -> bool {
        self.metabolites.len() == 1
    }
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct Gene {
    pub id: String,
    pub name: String,
    pub annotation: Annotation,
    pub notes: Notes,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct Compartment {
    pub id: String,
    pub name: String,
}

/// A linear constraint on fluxes beyond mass balance:
/// `lower <= sum c * v[reaction] <= upper`. Coupling constraints (COBRA
/// Toolbox `C v <= d`), enzyme pools and SBML fbc user-defined constraints
/// are of this form.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Constraint {
    pub id: String,
    pub name: String,
    /// `(reaction index, coefficient)`, without zeros or repeated reactions.
    pub reactions: Vec<(usize, f64)>,
    pub lower_bound: f64,
    pub upper_bound: f64,
}

#[derive(Debug, Clone)]
pub struct Model {
    pub id: String,
    pub name: String,
    /// Model-level cross-references by namespace.
    pub annotation: Annotation,
    /// Model-level key/value notes.
    pub notes: Notes,
    pub(crate) compartments: Vec<Compartment>,
    pub(crate) metabolites: Vec<Metabolite>,
    pub(crate) reactions: Vec<Reaction>,
    pub(crate) genes: Vec<Gene>,
    pub(crate) constraints: Vec<Constraint>,
    /// Maximize (true, the default for models read from files) or minimize
    /// the reactions' objective coefficients.
    pub maximize: bool,
    met_ids: Ids,
    rxn_ids: Ids,
    gene_ids: Ids,
    constraint_ids: Ids,
}

impl Default for Model {
    fn default() -> Model {
        Model::new("")
    }
}

impl Model {
    pub fn new(id: impl Into<String>) -> Model {
        Model {
            id: id.into(),
            name: String::new(),
            annotation: Annotation::new(),
            notes: Notes::new(),
            compartments: Vec::new(),
            metabolites: Vec::new(),
            reactions: Vec::new(),
            genes: Vec::new(),
            constraints: Vec::new(),
            maximize: true,
            met_ids: Ids::new("metabolite"),
            rxn_ids: Ids::new("reaction"),
            gene_ids: Ids::new("gene"),
            constraint_ids: Ids::new("constraint"),
        }
    }

    /// Checks stored IDs, references, bounds and coefficients without solving.
    /// Run this after direct field edits. Writers and problem constructors
    /// also run it before using model indices.
    pub fn validate(&self) -> Result<(), Error> {
        fn ids<T: Identified>(items: &[T], index: &Ids) -> Result<(), Error> {
            if index.iter().ne(items.iter().map(Identified::id)) {
                return Err(Error::Model(format!("{} IDs do not match their index", index.kind())));
            }
            Ok(())
        }
        ids(&self.metabolites, &self.met_ids)?;
        ids(&self.genes, &self.gene_ids)?;
        ids(&self.reactions, &self.rxn_ids)?;
        ids(&self.constraints, &self.constraint_ids)?;
        let mut compartments = std::collections::HashSet::new();
        for c in &self.compartments {
            if !compartments.insert(&c.id) {
                return Err(Error::Model(format!("duplicate compartment {:?}", c.id)));
            }
        }
        let mut seen = std::collections::HashSet::new();
        let mut unique = |kind: &str, id: &str, terms: &[(usize, f64)]| {
            seen.clear();
            for &(i, value) in terms {
                if value == 0.0 || !seen.insert(i) {
                    return Err(Error::Model(format!("{kind} {id:?} has a zero or repeated term at index {i}")));
                }
            }
            Ok(())
        };
        for r in &self.reactions {
            self.validate_reaction(r)?;
            unique("reaction", &r.id, &r.metabolites)?;
        }
        for c in &self.constraints {
            self.validate_constraint(c)?;
            unique("constraint", &c.id, &c.reactions)?;
        }
        Ok(())
    }

    fn validate_reaction(&self, r: &Reaction) -> Result<(), Error> {
        check_bounds("reaction", &r.id, r.lower_bound, r.upper_bound)?;
        check_finite("reaction", &r.id, "objective coefficient", r.objective_coefficient)?;
        for &(i, value) in &r.metabolites {
            check_finite("reaction", &r.id, "stoichiometric coefficient", value)?;
            if i >= self.metabolites.len() {
                return Err(Error::Model(format!(
                    "reaction {:?} refers to metabolite index {i}, model has {}",
                    r.id,
                    self.metabolites.len()
                )));
            }
        }
        fn validate_rule(rule: &Gpr, count: usize, id: &str) -> Result<(), Error> {
            match rule {
                Gpr::Gene(i) if *i >= count => Err(Error::Model(format!("reaction {id:?} refers to gene index {i}"))),
                Gpr::Gene(_) => Ok(()),
                Gpr::And(xs) | Gpr::Or(xs) if xs.is_empty() => {
                    Err(Error::Model(format!("reaction {id:?} has an empty gene rule group")))
                }
                Gpr::And(xs) | Gpr::Or(xs) => xs.iter().try_for_each(|x| validate_rule(x, count, id)),
            }
        }
        if let Some(g) = &r.gpr {
            validate_rule(g, self.genes.len(), &r.id)?;
        }
        Ok(())
    }

    fn validate_constraint(&self, c: &Constraint) -> Result<(), Error> {
        check_bounds("constraint", &c.id, c.lower_bound, c.upper_bound)?;
        for &(j, value) in &c.reactions {
            check_finite("constraint", &c.id, "coefficient", value)?;
            if j >= self.reactions.len() {
                return Err(Error::Model(format!(
                    "constraint {:?} refers to reaction index {j}, model has {}",
                    c.id,
                    self.reactions.len()
                )));
            }
        }
        Ok(())
    }

    pub fn compartments(&self) -> &[Compartment] {
        &self.compartments
    }

    pub fn metabolites(&self) -> &[Metabolite] {
        &self.metabolites
    }

    pub fn reactions(&self) -> &[Reaction] {
        &self.reactions
    }

    pub fn genes(&self) -> &[Gene] {
        &self.genes
    }

    pub fn constraints(&self) -> &[Constraint] {
        &self.constraints
    }

    /// The compartments, to change freely: metabolites name theirs by id.
    pub fn compartments_mut(&mut self) -> &mut Vec<Compartment> {
        &mut self.compartments
    }

    /// The metabolites, to change their fields; see [`Model::reactions_mut`].
    pub fn metabolites_mut(&mut self) -> ItemsMut<'_, Metabolite> {
        ItemsMut {
            links: Links::Metabolites(&mut self.reactions),
            items: &mut self.metabolites,
            ids: &mut self.met_ids,
            id_mut: |item| &mut item.id,
        }
    }

    /// The reactions, to change their fields: names, bounds, annotations,
    /// even ids. A slice, so reactions are only added and removed with
    /// [`Model::add_reaction`] and [`Model::remove_reactions`], which keep
    /// the indices that refer to them right. Changed ids take effect when the
    /// returned value is dropped. Reordering keeps references attached to
    /// their IDs. Prefer [`Model::rename_reaction`] and [`Model::reorder_reactions`]
    /// for checked edits that return errors before making changes.
    ///
    /// # Panics
    ///
    /// When dropped, if two reactions have the same id.
    pub fn reactions_mut(&mut self) -> ItemsMut<'_, Reaction> {
        ItemsMut {
            links: Links::Reactions(&mut self.constraints),
            items: &mut self.reactions,
            ids: &mut self.rxn_ids,
            id_mut: |item| &mut item.id,
        }
    }

    /// The genes, to change their fields; see [`Model::reactions_mut`].
    pub fn genes_mut(&mut self) -> ItemsMut<'_, Gene> {
        ItemsMut {
            links: Links::Genes(&mut self.reactions),
            items: &mut self.genes,
            ids: &mut self.gene_ids,
            id_mut: |item| &mut item.id,
        }
    }

    /// The constraints, to change their fields; see [`Model::reactions_mut`].
    pub fn constraints_mut(&mut self) -> ItemsMut<'_, Constraint> {
        ItemsMut { links: Links::None, items: &mut self.constraints, ids: &mut self.constraint_ids, id_mut: |item| &mut item.id }
    }

    /// Rename a reaction without moving it. An unknown key or duplicate ID leaves the model unchanged.
    pub fn rename_reaction(&mut self, key: impl Key, name: impl Into<String>) -> Result<(), Error> {
        let name = name.into();
        let i = self.rxn_ids.rename(key, &name)?;
        self.reactions[i].id = name;
        Ok(())
    }

    /// List every reaction once, by ID or original index, in the desired order.
    /// References follow the items. Invalid orders leave the model unchanged.
    pub fn reorder_reactions<K: Key>(&mut self, order: impl IntoIterator<Item = K>) -> Result<(), Error> {
        self.validate()?;
        let positions = self.rxn_ids.reorder(&mut self.reactions, order)?;
        Links::Reactions(&mut self.constraints).remap(&positions);
        Ok(())
    }

    /// Rename a metabolite without moving it. An unknown key or duplicate ID leaves the model unchanged.
    pub fn rename_metabolite(&mut self, key: impl Key, name: impl Into<String>) -> Result<(), Error> {
        let name = name.into();
        let i = self.met_ids.rename(key, &name)?;
        self.metabolites[i].id = name;
        Ok(())
    }

    /// List every metabolite once, by ID or original index, in the desired order.
    /// References follow the items. Invalid orders leave the model unchanged.
    pub fn reorder_metabolites<K: Key>(&mut self, order: impl IntoIterator<Item = K>) -> Result<(), Error> {
        self.validate()?;
        let positions = self.met_ids.reorder(&mut self.metabolites, order)?;
        Links::Metabolites(&mut self.reactions).remap(&positions);
        Ok(())
    }

    /// Rename a gene without moving it. An unknown key or duplicate ID leaves the model unchanged.
    pub fn rename_gene(&mut self, key: impl Key, name: impl Into<String>) -> Result<(), Error> {
        let name = name.into();
        let i = self.gene_ids.rename(key, &name)?;
        self.genes[i].id = name;
        Ok(())
    }

    /// List every gene once, by ID or original index, in the desired order.
    /// References follow the items. Invalid orders leave the model unchanged.
    pub fn reorder_genes<K: Key>(&mut self, order: impl IntoIterator<Item = K>) -> Result<(), Error> {
        self.validate()?;
        let positions = self.gene_ids.reorder(&mut self.genes, order)?;
        Links::Genes(&mut self.reactions).remap(&positions);
        Ok(())
    }

    /// Rename a constraint without moving it. An unknown key or duplicate ID leaves the model unchanged.
    pub fn rename_constraint(&mut self, key: impl Key, name: impl Into<String>) -> Result<(), Error> {
        let name = name.into();
        let i = self.constraint_ids.rename(key, &name)?;
        self.constraints[i].id = name;
        Ok(())
    }

    /// List every constraint once, by ID or original index, in the desired order.
    /// References follow the items. Invalid orders leave the model unchanged.
    pub fn reorder_constraints<K: Key>(&mut self, order: impl IntoIterator<Item = K>) -> Result<(), Error> {
        self.validate()?;
        self.constraint_ids.reorder(&mut self.constraints, order)?;
        Ok(())
    }

    /// Sets a reaction's flux bounds: `0.0..=10.0`, `..=5.0`, `-1000.0..`,
    /// a single value (fixed), or a `(lower, upper)` pair.
    pub fn set_bounds(&mut self, reaction: impl Key, bounds: impl IntoBounds) -> Result<(), Error> {
        let j = self.require_reaction(reaction)?;
        let (lower, upper) = bounds.into_bounds();
        let r = &mut self.reactions[j];
        check_bounds("reaction", &r.id, lower, upper)?;
        (r.lower_bound, r.upper_bound) = (lower, upper);
        Ok(())
    }

    pub fn num_metabolites(&self) -> usize {
        self.metabolites.len()
    }

    pub fn num_reactions(&self) -> usize {
        self.reactions.len()
    }

    pub fn num_genes(&self) -> usize {
        self.genes.len()
    }

    pub fn metabolite_index(&self, id: &str) -> Option<usize> {
        self.met_ids.get(id)
    }

    pub fn reaction_index(&self, id: &str) -> Option<usize> {
        self.rxn_ids.get(id)
    }

    pub fn gene_index(&self, id: &str) -> Option<usize> {
        self.gene_ids.get(id)
    }

    pub fn constraint_index(&self, id: &str) -> Option<usize> {
        self.constraint_ids.get(id)
    }

    /// The index of a reaction given by id or index; an unknown id's error
    /// names the closest one.
    pub fn require_reaction(&self, reaction: impl Key) -> Result<usize, Error> {
        self.rxn_ids.require(reaction)
    }

    pub fn require_metabolite(&self, metabolite: impl Key) -> Result<usize, Error> {
        self.met_ids.require(metabolite)
    }

    pub fn require_gene(&self, gene: impl Key) -> Result<usize, Error> {
        self.gene_ids.require(gene)
    }

    pub fn require_constraint(&self, constraint: impl Key) -> Result<usize, Error> {
        self.constraint_ids.require(constraint)
    }

    /// Reaction ids, in order.
    pub fn reaction_ids(&self) -> &Ids {
        &self.rxn_ids
    }

    pub fn metabolite_ids(&self) -> &Ids {
        &self.met_ids
    }

    pub fn gene_ids(&self) -> &Ids {
        &self.gene_ids
    }

    pub fn constraint_ids(&self) -> &Ids {
        &self.constraint_ids
    }

    pub fn add_metabolite(&mut self, metabolite: Metabolite) -> Result<usize, Error> {
        let i =
            self.met_ids.push(&metabolite.id).ok_or_else(|| Error::Model(format!("duplicate metabolite {:?}", metabolite.id)))?;
        self.metabolites.push(metabolite);
        Ok(i)
    }

    pub fn add_gene(&mut self, gene: Gene) -> Result<usize, Error> {
        let i = self.gene_ids.push(&gene.id).ok_or_else(|| Error::Model(format!("duplicate gene {:?}", gene.id)))?;
        self.genes.push(gene);
        Ok(i)
    }

    /// Index of gene `id`, adding it if missing.
    pub fn gene_or_insert(&mut self, id: &str) -> usize {
        match self.gene_index(id) {
            Some(i) => i,
            None => self.add_gene(Gene { id: id.into(), ..Default::default() }).unwrap(),
        }
    }

    /// Adds a reaction. Its stoichiometry is normalized: repeated metabolites
    /// are summed (SBML semantics) and zero coefficients dropped. To write a
    /// reaction as an equation, use [`Model::reaction`].
    pub fn add_reaction(&mut self, mut reaction: Reaction) -> Result<usize, Error> {
        if self.rxn_ids.get(&reaction.id).is_some() {
            return Err(Error::Model(format!("duplicate reaction {:?}", reaction.id)));
        }
        self.validate_reaction(&reaction)?;
        reaction.metabolites = normalize(&reaction.metabolites, "reaction", &reaction.id)?;
        let j = self.rxn_ids.push(&reaction.id).unwrap();
        self.reactions.push(reaction);
        Ok(j)
    }

    /// Removes reactions (ids or indices). Later reactions move down to fill
    /// the gaps; constraint terms on removed reactions are dropped.
    /// Metabolites and genes stay, even if no reaction uses them any more.
    pub fn remove_reactions<K: Key>(&mut self, reactions: impl IntoIterator<Item = K>) -> Result<(), Error> {
        // Renumbering dereferences constraint indices. Check them before
        // changing the reaction list, even when the caller edited fields directly.
        for c in &self.constraints {
            self.validate_constraint(c)?;
        }
        let mut gone = vec![false; self.reactions.len()];
        for r in reactions {
            gone[self.require_reaction(r)?] = true;
        }
        let mut new_index = vec![usize::MAX; gone.len()];
        let mut next = 0;
        for (j, &g) in gone.iter().enumerate() {
            if !g {
                new_index[j] = next;
                next += 1;
            }
        }
        let mut j = 0;
        self.reactions.retain(|_| {
            j += 1;
            !gone[j - 1]
        });
        self.rxn_ids = Ids::from_iter("reaction", self.reactions.iter().map(|r| r.id.as_str()));
        for c in &mut self.constraints {
            c.reactions.retain(|&(j, _)| !gone[j]);
            for t in &mut c.reactions {
                t.0 = new_index[t.0];
            }
        }
        Ok(())
    }

    /// Removes constraints (ids or indices); `remove_constraints(0..n)`
    /// removes them all.
    pub fn remove_constraints<K: Key>(&mut self, constraints: impl IntoIterator<Item = K>) -> Result<(), Error> {
        let mut gone = vec![false; self.constraints.len()];
        for c in constraints {
            gone[self.require_constraint(c)?] = true;
        }
        let mut k = 0;
        self.constraints.retain(|_| {
            k += 1;
            !gone[k - 1]
        });
        self.constraint_ids = Ids::from_iter("constraint", self.constraints.iter().map(|c| c.id.as_str()));
        Ok(())
    }

    /// Adds a constraint. Repeated reactions are summed and zero coefficients
    /// dropped.
    pub fn add_constraint(&mut self, mut constraint: Constraint) -> Result<usize, Error> {
        if self.constraint_ids.get(&constraint.id).is_some() {
            return Err(Error::Model(format!("duplicate constraint {:?}", constraint.id)));
        }
        self.validate_constraint(&constraint)?;
        constraint.reactions = normalize(&constraint.reactions, "constraint", &constraint.id)?;
        let k = self.constraint_ids.push(&constraint.id).unwrap();
        self.constraints.push(constraint);
        Ok(k)
    }

    /// Adds the constraint `bounds ∋ sum c * v[reaction]`, e.g.
    /// `model.constrain("pool", [("PGK", -1.0), ("PYK", 1.0)], ..=12.0)`.
    pub fn constrain<K: Key>(
        &mut self,
        id: &str,
        terms: impl IntoIterator<Item = (K, f64)>,
        bounds: impl IntoBounds,
    ) -> Result<usize, Error> {
        let reactions = terms.into_iter().map(|(r, c)| Ok((self.require_reaction(r)?, c))).collect::<Result<_, Error>>()?;
        let (lower_bound, upper_bound) = bounds.into_bounds();
        self.add_constraint(Constraint { id: id.into(), reactions, lower_bound, upper_bound, ..Default::default() })
    }

    /// Parses `rule` (`"b0001 and (b0002 or b0003)"`) and sets it as the
    /// reaction's rule, adding genes the model doesn't have.
    pub fn set_gene_rule(&mut self, reaction: impl Key, rule: &str) -> Result<(), Error> {
        let j = self.require_reaction(reaction)?;
        let expr = Expr::parse(rule).map_err(|message| Error::Gpr { rule: rule.into(), message })?;
        let gpr = expr.map(|e| e.resolve(&mut |g| self.gene_or_insert(g)));
        self.reactions[j].gpr = gpr;
        Ok(())
    }

    /// Reaction `j`'s rule in COBRA syntax (empty if none).
    pub fn gene_rule(&self, j: usize) -> String {
        self.reactions[j].gpr.as_ref().map_or_else(String::new, |g| g.to_string_with(&|i| self.genes[i].id.clone()))
    }

    /// Objective coefficients by reaction.
    pub fn objective(&self) -> Vec<f64> {
        self.reactions.iter().map(|r| r.objective_coefficient).collect()
    }

    /// Replaces the objective with `(reaction, coefficient)` terms.
    pub fn set_objective<K: Key>(&mut self, terms: impl IntoIterator<Item = (K, f64)>, maximize: bool) -> Result<(), Error> {
        let terms: Vec<(usize, f64)> = terms
            .into_iter()
            .map(|(r, c)| {
                let j = self.require_reaction(r)?;
                check_finite("reaction", &self.reactions[j].id, "objective coefficient", c)?;
                Ok((j, c))
            })
            .collect::<Result<_, Error>>()?;
        check_once(&terms, |j| self.reactions[j].id.clone())?;
        for r in &mut self.reactions {
            r.objective_coefficient = 0.0;
        }
        for (j, c) in terms {
            self.reactions[j].objective_coefficient = c;
        }
        self.maximize = maximize;
        Ok(())
    }

    /// Makes the objective to maximize one reaction's flux.
    pub fn maximize(&mut self, reaction: impl Key) -> Result<(), Error> {
        self.set_objective([(reaction, 1.0)], true)
    }

    /// Makes the objective to minimize one reaction's flux.
    pub fn minimize(&mut self, reaction: impl Key) -> Result<(), Error> {
        self.set_objective([(reaction, 1.0)], false)
    }

    /// The stoichiometric matrix by metabolite row: `(reaction index, coefficient)`.
    pub fn stoichiometry_rows(&self) -> Vec<Vec<(usize, f64)>> {
        let mut rows = vec![Vec::new(); self.metabolites.len()];
        for (j, r) in self.reactions.iter().enumerate() {
            for &(i, c) in &r.metabolites {
                rows[i].push((j, c));
            }
        }
        rows
    }

    /// Reactions whose rule fails when `knocked_out` genes are removed.
    /// Reactions without a rule are never affected.
    pub fn reactions_disabled_by(&self, knocked_out: &[usize]) -> Vec<usize> {
        let active = |g: usize| !knocked_out.contains(&g);
        self.reactions
            .iter()
            .enumerate()
            .filter(|(_, r)| r.gpr.as_ref().is_some_and(|g| !g.is_active(&active)))
            .map(|(j, _)| j)
            .collect()
    }
}

/// Something with an id: what [`ItemsMut`] keeps an index of.
pub trait Identified {
    fn id(&self) -> &str;
}

macro_rules! identified {
    ($($t:ty),*) => {$(
        impl Identified for $t {
            fn id(&self) -> &str {
                &self.id
            }
        }
    )*};
}
identified!(Metabolite, Reaction, Gene, Constraint);

/// A model's metabolites, reactions, genes or constraints, to change their
/// fields: a slice (see [`Model::reactions_mut`]). When dropped, it brings the
/// model's index of ids up to date. Duplicate ids cause a panic. On a
/// duplicate or during panic unwinding, the original ids are restored by
/// position. Other field edits and changes to item order are not undone.
/// On success, references follow retained IDs. Removed IDs correspond to
/// new names in order. Finish a reorder before starting a batch of renames.
pub struct ItemsMut<'a, T: Identified> {
    links: Links<'a>,
    items: &'a mut [T],
    ids: &'a mut Ids,
    id_mut: fn(&mut T) -> &mut String,
}

// Only these three relationships use positions in another collection.
enum Links<'a> {
    None,
    Metabolites(&'a mut [Reaction]),
    Reactions(&'a mut [Constraint]),
    Genes(&'a mut [Reaction]),
}

impl Links<'_> {
    fn remap(&mut self, positions: &[usize]) {
        let update = |index: &mut usize| {
            if let Some(&next) = positions.get(*index) {
                *index = next;
            }
        };
        fn rule(g: &mut Gpr, update: &impl Fn(&mut usize)) {
            match g {
                Gpr::Gene(i) => update(i),
                Gpr::And(xs) | Gpr::Or(xs) => xs.iter_mut().for_each(|x| rule(x, update)),
            }
        }
        match self {
            Self::None => {}
            Self::Metabolites(rows) => rows.iter_mut().flat_map(|r| &mut r.metabolites).for_each(|(i, _)| update(i)),
            Self::Reactions(rows) => rows.iter_mut().flat_map(|c| &mut c.reactions).for_each(|(i, _)| update(i)),
            Self::Genes(rows) => rows.iter_mut().filter_map(|r| r.gpr.as_mut()).for_each(|g| rule(g, &update)),
        }
    }
}

impl<T: Identified> std::ops::Deref for ItemsMut<'_, T> {
    type Target = [T];
    fn deref(&self) -> &[T] {
        self.items
    }
}

impl<T: Identified> std::ops::DerefMut for ItemsMut<'_, T> {
    fn deref_mut(&mut self) -> &mut [T] {
        self.items
    }
}

impl<T: Identified> ItemsMut<'_, T> {
    fn restore_ids(&mut self) {
        for (item, original) in self.items.iter_mut().zip(self.ids.iter()) {
            let id = (self.id_mut)(item);
            if id != original {
                original.clone_into(id);
            }
        }
    }
}

impl<T: Identified> Drop for ItemsMut<'_, T> {
    fn drop(&mut self) {
        if self.items.iter().enumerate().all(|(i, x)| self.ids.id(i) == x.id()) {
            return;
        }
        if std::thread::panicking() {
            self.restore_ids();
            return;
        }
        // The old index doubles as the rollback record until every id is unique.
        let mut next = Ids::new(self.ids.kind());
        for item in self.items.iter() {
            if next.push(item.id()).is_none() {
                let duplicate = item.id().to_owned();
                self.restore_ids();
                panic!("two {}s have the id {duplicate:?}", self.ids.kind());
            }
        }
        // Surviving IDs identify moves. Match removed IDs to new names in
        // order, so a rename in place leaves its references alone.
        if !matches!(self.links, Links::None) {
            let mut renamed = next.iter().enumerate().filter(|(_, id)| self.ids.get(id).is_none());
            let positions: Vec<_> = self
                .ids
                .iter()
                .map(|id| next.get(id).unwrap_or_else(|| renamed.next().expect("one replacement per missing ID").0))
                .collect();
            if positions.iter().copied().ne(0..positions.len()) {
                self.links.remap(&positions);
            }
        }
        *self.ids = next;
    }
}

/// Objective terms name each reaction once: two coefficients for one
/// reaction are more likely a mistake than a sum.
pub(crate) fn check_once(terms: &[(usize, f64)], id: impl Fn(usize) -> String) -> Result<(), Error> {
    let mut seen = std::collections::HashSet::new();
    match terms.iter().find(|(j, _)| !seen.insert(*j)) {
        Some(&(j, _)) => Err(Error::Model(format!("the objective names reaction {:?} twice", id(j)))),
        None => Ok(()),
    }
}

/// A coefficient the LP can hold: not NaN or infinite.
pub(crate) fn check_finite(kind: &str, id: &str, what: &str, x: f64) -> Result<(), Error> {
    if !x.is_finite() {
        return Err(Error::Model(format!("{kind} {id:?} has {what} {x}")));
    }
    Ok(())
}

pub(crate) fn check_bounds(kind: &str, id: &str, lower: f64, upper: f64) -> Result<(), Error> {
    feasible::validate_bounds((lower, upper))
        .map(|_| ())
        .map_err(|_| Error::Model(format!("{kind} {id:?} has bounds [{lower}, {upper}]")))
}

// Keep first-appearance order. A rounded partial sum cannot be repaired
// later, even if the solver accumulates the remaining terms exactly.
pub(crate) fn normalize(terms: &[(usize, f64)], kind: &str, id: &str) -> Result<Vec<(usize, f64)>, Error> {
    let groups = grouped(terms);
    let mut result = Vec::with_capacity(groups.len());
    for (index, (first, rest)) in groups {
        let value = if rest.is_empty() {
            check_finite(kind, id, "coefficient", first)?;
            first
        } else {
            combined(std::iter::once(first).chain(rest), kind, id)?
        };
        if value != 0. {
            result.push((index, value));
        }
    }
    Ok(result)
}

// Most indices occur once. Only duplicates need a separate allocation.
pub(crate) fn grouped(terms: &[(usize, f64)]) -> indexmap::IndexMap<usize, (f64, Vec<f64>)> {
    let mut groups = indexmap::IndexMap::<_, (f64, Vec<_>)>::with_capacity(terms.len());
    for &(index, value) in terms {
        groups.entry(index).and_modify(|(_, rest)| rest.push(value)).or_insert((value, Vec::new()));
    }
    groups
}

pub(crate) fn combined(values: impl IntoIterator<Item = f64>, kind: &str, id: &str) -> Result<f64, Error> {
    feasible::sum_coefficients(values).map_err(|_| Error::Model(format!("{kind} {id:?} has a non-finite combined coefficient")))
}

#[cfg(test)]
mod id_edit_tests {
    use super::*;
    use std::panic::{AssertUnwindSafe, catch_unwind};

    #[test]
    fn failed_edits_restore_ids_and_keep_the_original_panic() {
        let mut model = Model::default();
        for id in ["a", "b", "c"] {
            model.add_gene(Gene { id: id.into(), ..Default::default() }).unwrap();
        }
        for (new_id, interrupted) in [("a", false), ("a", true), ("d", true)] {
            let error = catch_unwind(AssertUnwindSafe(|| {
                let mut items = model.genes_mut();
                items[2].id = "other".into();
                items[1].id = new_id.into();
                if interrupted {
                    panic!("interrupted");
                }
            }))
            .unwrap_err();
            if interrupted {
                assert_eq!(error.downcast_ref::<&str>(), Some(&"interrupted"));
            }
            for (i, id) in ["a", "b", "c"].into_iter().enumerate() {
                assert_eq!(model.genes()[i].id, id);
                assert_eq!(model.gene_ids().id(i), id);
                assert_eq!(model.gene_index(id), Some(i));
            }
        }
        model.genes_mut().swap(0, 2);
        assert_eq!(model.gene_index("a"), Some(2));
        assert_eq!(model.gene_index("c"), Some(0));
    }
}
