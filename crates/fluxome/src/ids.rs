//! Ids and the [`Key`] trait: everything that names a reaction, metabolite,
//! gene or constraint takes either its id (`"PGK"`) or its index (`3`).

use std::collections::HashMap;

use crate::Error;

/// The ids of one kind of entity, in order, with a reverse index.
#[derive(Debug, Clone, Default)]
pub struct Ids {
    kind: &'static str,
    ids: Vec<String>,
    index: HashMap<String, usize>,
}

impl Ids {
    pub(crate) fn new(kind: &'static str) -> Ids {
        Ids { kind, ..Default::default() }
    }

    #[cfg(test)]
    pub(crate) fn from_iter<'a>(kind: &'static str, ids: impl IntoIterator<Item = &'a str>) -> Ids {
        let mut out = Ids::new(kind);
        for id in ids {
            out.push(id);
        }
        out
    }

    /// Adds `id` at the end, returning its index, or `None` if it is taken.
    pub(crate) fn push(&mut self, id: &str) -> Option<usize> {
        if self.index.contains_key(id) {
            return None;
        }
        let i = self.ids.len();
        self.index.insert(id.to_string(), i);
        self.ids.push(id.to_string());
        Some(i)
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
        self.index.get(id).copied()
    }

    /// The id at index `i`.
    pub fn id(&self, i: usize) -> &str {
        &self.ids[i]
    }

    pub fn iter(&self) -> impl ExactSizeIterator<Item = &str> {
        self.ids.iter().map(String::as_str)
    }

    /// Resolves `key`, with an error naming the closest id if it is unknown.
    pub fn require(&self, key: impl Key) -> Result<usize, Error> {
        key.resolve(self)
    }

    fn not_found(&self, id: &str) -> Error {
        Error::NotFound { kind: self.kind, id: id.to_string(), suggestion: self.closest(id) }
    }

    /// The id most like `id`: equal ignoring case, or else within a small
    /// edit distance.
    fn closest(&self, id: &str) -> Option<String> {
        if let Some(same) = self.ids.iter().find(|x| x.eq_ignore_ascii_case(id)) {
            return Some(same.clone());
        }
        let lower = id.to_ascii_lowercase();
        let limit = (id.chars().count() / 4).clamp(1, 3);
        self.ids
            .iter()
            .map(|x| (edit_distance(&lower, &x.to_ascii_lowercase()), x))
            .filter(|(d, _)| *d <= limit)
            .min_by_key(|(d, _)| *d)
            .map(|(_, x)| x.clone())
    }
}

/// Levenshtein distance.
fn edit_distance(a: &str, b: &str) -> usize {
    let b: Vec<char> = b.chars().collect();
    let mut prev: Vec<usize> = (0..=b.len()).collect();
    for (i, ca) in a.chars().enumerate() {
        let mut cur = vec![i + 1; b.len() + 1];
        for (j, &cb) in b.iter().enumerate() {
            cur[j + 1] = (prev[j] + usize::from(ca != cb)).min(prev[j + 1] + 1).min(cur[j] + 1);
        }
        prev = cur;
    }
    prev[b.len()]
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
        assert_eq!(edit_distance("kitten", "sitting"), 3);
    }
}
