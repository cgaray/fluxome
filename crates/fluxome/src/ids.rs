//! Ids and the [`Key`] trait: everything that names a reaction, metabolite,
//! gene or constraint takes either its id (`"PGK"`) or its index (`3`).

use std::sync::Arc;

use indexmap::IndexSet;

use crate::Error;

/// The ids of one kind of entity, in order, with a reverse index.
#[derive(Debug, Clone, Default)]
pub struct Ids {
    kind: &'static str,
    ids: IndexSet<Arc<str>>,
}

impl Ids {
    pub(crate) fn new(kind: &'static str) -> Ids {
        Ids { kind, ..Default::default() }
    }

    pub(crate) fn from_iter<'a>(kind: &'static str, ids: impl IntoIterator<Item = &'a str>) -> Ids {
        Ids { kind, ids: ids.into_iter().map(Arc::from).collect() }
    }

    /// Adds `id` at the end, returning its index, or `None` if it is taken.
    pub(crate) fn push(&mut self, id: &str) -> Option<usize> {
        let (i, inserted) = self.ids.insert_full(Arc::from(id));
        inserted.then_some(i)
    }

    // Key is public, so a custom implementation may return an invalid index.
    fn edit_index(&self, key: impl Key) -> Result<usize, Error> {
        self.require(key)?.resolve(self)
    }

    pub(crate) fn rename(&mut self, key: impl Key, name: &str) -> Result<usize, Error> {
        let i = self.edit_index(key)?;
        self.ids.replace_index(i, Arc::from(name)).map_err(|_| Error::Model(format!("duplicate {} {name:?}", self.kind)))?;
        Ok(i)
    }

    /// Apply a complete order to the items and index, returning old-to-new
    /// positions for references. Resolve every key against the original order.
    pub(crate) fn reorder<T, K: Key>(
        &mut self,
        items: &mut [T],
        order: impl IntoIterator<Item = K>,
    ) -> Result<Vec<usize>, Error> {
        let mut positions = vec![usize::MAX; self.len()];
        for (new, key) in order.into_iter().enumerate() {
            let old = self.edit_index(key)?;
            if positions[old] != usize::MAX {
                return Err(Error::Model(format!("duplicate {} {:?} in order", self.kind, self.id(old))));
            }
            positions[old] = new;
        }
        if let Some(i) = positions.iter().position(|&p| p == usize::MAX) {
            return Err(Error::Model(format!("missing {} {:?} in order", self.kind, self.id(i))));
        }

        // Each swap puts one item in its final slot. Carry its destination
        // along with the item and keep the original map for the caller.
        let mut destinations = positions.clone();
        for i in 0..destinations.len() {
            while destinations[i] != i {
                let j = destinations[i];
                items.swap(i, j);
                self.ids.swap_indices(i, j);
                destinations.swap(i, j);
            }
        }
        Ok(positions)
    }

    /// What these are ids of: `"reaction"`, `"gene"`, ...
    pub fn kind(&self) -> &'static str {
        self.kind
    }

    pub fn len(&self) -> usize {
        self.ids.len()
    }

    pub fn is_empty(&self) -> bool {
        self.ids.is_empty()
    }

    pub fn get(&self, id: &str) -> Option<usize> {
        self.ids.get_index_of(id)
    }

    /// The id at index `i`.
    pub fn id(&self, i: usize) -> &str {
        &self.ids[i]
    }

    pub fn iter(&self) -> impl ExactSizeIterator<Item = &str> {
        self.ids.iter().map(AsRef::as_ref)
    }

    /// Resolves `key`, with an error naming the closest id if it is unknown.
    pub fn require(&self, key: impl Key) -> Result<usize, Error> {
        key.resolve(self)
    }

    fn not_found(&self, id: &str) -> Error {
        Error::NotFound { kind: self.kind, id: id.to_string(), suggestion: self.closest(id) }
    }

    /// The id most like `id`: equal ignoring case, within a small edit
    /// distance, or else the only id that starts with or contains it.
    fn closest(&self, id: &str) -> Option<String> {
        if let Some(same) = self.ids.iter().find(|x| x.eq_ignore_ascii_case(id)) {
            return Some(same.to_string());
        }
        let lower = id.to_ascii_lowercase();
        let limit = (id.chars().count() / 4).clamp(1, 3);
        let near = self
            .ids
            .iter()
            .map(|x| (strsim::osa_distance(&lower, &x.to_ascii_lowercase()), x))
            .filter(|(d, _)| *d <= limit)
            .min_by_key(|(d, _)| *d)
            .map(|(_, x)| x.to_string());
        let only = |test: &dyn Fn(&str) -> bool| {
            let mut hits = self.ids.iter().filter(|x| test(&x.to_ascii_lowercase()));
            match (hits.next(), hits.next()) {
                (Some(x), None) => Some(x.to_string()),
                _ => None,
            }
        };
        near.or_else(|| only(&|x| x.starts_with(&lower))).or_else(|| only(&|x| x.contains(&lower)))
    }
}

/// An id or an index naming one entity of a model: `"PGK"`, `String`, or
/// `usize`.
pub trait Key {
    fn resolve(&self, ids: &Ids) -> Result<usize, Error>;
}

impl Key for usize {
    fn resolve(&self, ids: &Ids) -> Result<usize, Error> {
        if *self < ids.len() {
            Ok(*self)
        } else {
            Err(Error::NotFound { kind: ids.kind, id: format!("#{self} (there are {})", ids.len()), suggestion: None })
        }
    }
}

impl Key for &str {
    fn resolve(&self, ids: &Ids) -> Result<usize, Error> {
        ids.get(self).ok_or_else(|| ids.not_found(self))
    }
}

impl Key for String {
    fn resolve(&self, ids: &Ids) -> Result<usize, Error> {
        self.as_str().resolve(ids)
    }
}

impl Key for &String {
    fn resolve(&self, ids: &Ids) -> Result<usize, Error> {
        self.as_str().resolve(ids)
    }
}

impl Key for &usize {
    fn resolve(&self, ids: &Ids) -> Result<usize, Error> {
        (**self).resolve(ids)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn repeated_ids_keep_their_first_position() {
        let mut ids = Ids::from_iter("item", ["z", "α", "z", "Z", "α"]);
        assert_eq!(ids.push("α"), None);
        assert_eq!(ids.push("a"), Some(3));
        assert!(ids.iter().eq(["z", "α", "Z", "a"]));
        for (i, id) in ids.iter().enumerate() {
            assert_eq!(ids.get(id), Some(i));
            assert_eq!(ids.id(i), id);
        }
    }

    #[test]
    fn cloned_indexes_share_text_but_grow_independently() {
        let ids = Ids::from_iter("item", ["a", "b"]);
        let mut copy = ids.clone();
        assert!(std::ptr::eq(ids.id(0), copy.id(0)));
        assert_eq!(copy.push("a"), None);
        assert_eq!(copy.push("c"), Some(2));
        assert_eq!(ids.get("c"), None);
        drop(ids);
        assert_eq!(copy.get("b"), Some(1));
        assert!(copy.iter().eq(["a", "b", "c"]));
    }

    #[test]
    fn lookup_and_suggestions() {
        let ids = Ids::from_iter("reaction", ["PGK", "PFK", "EX_glc__D_e", "BIOMASS_Ecoli_core_w_GAM"]);
        assert_eq!(ids.require("PFK").unwrap(), 1);
        assert_eq!(ids.require(2).unwrap(), 2);
        assert!(ids.require(4).is_err());
        let suggestion = |id: &str| match ids.require(id) {
            Err(Error::NotFound { suggestion, .. }) => suggestion,
            _ => panic!(),
        };
        assert_eq!(suggestion("pgk").as_deref(), Some("PGK"));
        assert_eq!(suggestion("EX_glc_D_e").as_deref(), Some("EX_glc__D_e"));
        assert_eq!(suggestion("ZZZ"), None);
        assert_eq!(suggestion("PKF").as_deref(), Some("PFK"));
        assert_eq!(suggestion("biomass").as_deref(), Some("BIOMASS_Ecoli_core_w_GAM"));
        assert_eq!(suggestion("EX_glc").as_deref(), Some("EX_glc__D_e"));
        // `P` starts two ids
        assert_eq!(suggestion("P"), None);
    }
}
