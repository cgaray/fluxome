//! Gene expression data, and methods that fit fluxes to it: E-Flux
//! ([`Model::eflux`]), GIMME ([`Model::gimme`]) and iMAT ([`Model::imat`]).
//!
//! ```no_run
//! # fn main() -> fluxome::Result<()> {
//! use fluxome::Expression;
//!
//! let model = fluxome::read("e_coli_core.json")?;
//! let expr = Expression::read("expression.tsv")?;
//! let eflux = model.eflux(&expr).run()?;
//! let gimme = model.gimme(&expr).threshold(5.0).fraction(0.9).run()?;
//! let imat = model.imat(&expr).low(2.0).high(8.0).run()?;
//! println!("growth {} {} {}", eflux.objective, gimme.solution.objective, imat.solution.objective);
//! # Ok(())
//! # }
//! ```
//!
//! All three map gene values to reactions through the gene-reaction rules,
//! with `and` = min (a complex is limited by its scarcest subunit) and `or` =
//! sum (isozymes add up); `.rules(and, or)` changes this. Genes the data
//! lacks are left out of their rules ([`crate::gpr::Gpr::eval`]), and
//! reactions without a rule or without data are left alone.
//!
//! [`Model::eflux`]: crate::Model::eflux
//! [`Model::gimme`]: crate::Model::gimme
//! [`Model::imat`]: crate::Model::imat

pub mod eflux;
pub mod gimme;
pub mod imat;

use std::collections::HashMap;
use std::path::Path;
use std::str::FromStr;

use crate::{Error, Model};

/// How rules combine two gene values: `f64::min`, `f64::max`, `|a, b| a + b`, ...
pub type Combine = fn(f64, f64) -> f64;

/// `or` = sum, the default.
pub(crate) fn sum(a: f64, b: f64) -> f64 {
    a + b
}

/// Expression values by gene id.
///
/// Build one from `(gene, value)` pairs, a `HashMap<String, f64>`, or a file
/// with [`Expression::read`]. Ids the model doesn't have are ignored, and
/// the model's genes without a value are "missing"; [`Expression::coverage`]
/// counts both.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Expression {
    values: HashMap<String, f64>,
}

impl Expression {
    /// From `(gene id, value)` pairs; a repeated gene keeps its last value.
    pub fn new<K: Into<String>>(pairs: impl IntoIterator<Item = (K, f64)>) -> Expression {
        Expression { values: pairs.into_iter().map(|(k, v)| (k.into(), v)).collect() }
    }

    /// Reads a two-column file, gene then value, separated by tabs, commas or
    /// spaces, with or without a header line. Lines starting with `#` are
    /// comments; values `NA`, `NaN` or empty leave the gene missing. A gene
    /// listed twice is an error.
    pub fn read(path: impl AsRef<Path>) -> Result<Expression, Error> {
        let path = path.as_ref();
        let text = std::fs::read_to_string(path).map_err(|e| Error::io(path, e))?;
        text.parse::<Expression>().map_err(|e| match e {
            Error::Model(m) => Error::Model(format!("{}: {m}", path.display())),
            e => e,
        })
    }

    /// A gene's value.
    pub fn get(&self, gene: &str) -> Option<f64> {
        self.values.get(gene).copied()
    }

    /// Number of genes with a value.
    pub fn len(&self) -> usize {
        self.values.len()
    }

    pub fn is_empty(&self) -> bool {
        self.values.is_empty()
    }

    /// `(gene, value)` pairs, in no particular order.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = (&str, f64)> {
        self.values.iter().map(|(k, v)| (k.as_str(), *v))
    }

    /// Which of the model's genes the data covers.
    pub fn coverage(&self, model: &Model) -> Coverage {
        let mut unknown: Vec<String> = self.values.keys().filter(|g| model.gene_index(g).is_none()).cloned().collect();
        unknown.sort();
        let missing: Vec<String> =
            model.genes.iter().filter(|g| !self.values.contains_key(&g.id)).map(|g| g.id.clone()).collect();
        Coverage { matched: model.num_genes() - missing.len(), unknown, missing }
    }

    /// Values of the model's genes, by gene index.
    pub fn gene_values(&self, model: &Model) -> Vec<Option<f64>> {
        model.genes.iter().map(|g| self.get(&g.id)).collect()
    }

    /// Each reaction's value through its rule, combining genes with `and`
    /// and `or` (E-Flux's convention is `f64::min` and `|a, b| a + b`).
    /// `None` for a reaction without a rule, or none of whose genes has a
    /// value.
    pub fn reaction_values(&self, model: &Model, and: Combine, or: Combine) -> Vec<Option<f64>> {
        let genes = self.gene_values(model);
        model.reactions.iter().map(|r| r.gpr.as_ref().and_then(|g| g.eval(&|i| genes[i], and, or))).collect()
    }
}

impl<K: Into<String>> FromIterator<(K, f64)> for Expression {
    fn from_iter<I: IntoIterator<Item = (K, f64)>>(iter: I) -> Expression {
        Expression::new(iter)
    }
}

impl From<HashMap<String, f64>> for Expression {
    fn from(values: HashMap<String, f64>) -> Expression {
        Expression { values }
    }
}

impl FromStr for Expression {
    type Err = Error;

    /// Parses the file format of [`Expression::read`].
    fn from_str(text: &str) -> Result<Expression, Error> {
        let lines =
            text.lines().enumerate().map(|(i, l)| (i + 1, l.trim())).filter(|(_, l)| !l.is_empty() && !l.starts_with('#'));
        let mut values = HashMap::new();
        let mut first = true;
        for (n, line) in lines {
            let fields: Vec<&str> = if line.contains('\t') {
                line.split('\t').collect()
            } else if line.contains(',') {
                line.split(',').collect()
            } else {
                line.split_whitespace().collect()
            };
            let fields: Vec<&str> = fields.iter().map(|f| f.trim().trim_matches('"')).collect();
            if fields.len() != 2 {
                return Err(Error::Model(format!("line {n}: expected two columns (gene, value), found {}", fields.len())));
            }
            let (gene, value) = (fields[0], fields[1]);
            let value = match value {
                "" | "NA" | "na" | "N/A" => None,
                v => match v.parse::<f64>() {
                    Ok(x) if x.is_nan() => None,
                    Ok(x) if x.is_finite() => Some(x),
                    Ok(_) => return Err(Error::Model(format!("line {n}: gene {gene} has an infinite value"))),
                    // a header
                    Err(_) if first => {
                        first = false;
                        continue;
                    }
                    Err(_) => return Err(Error::Model(format!("line {n}: {v:?} is not a number"))),
                },
            };
            first = false;
            if gene.is_empty() {
                return Err(Error::Model(format!("line {n}: no gene id")));
            }
            if values.contains_key(gene) {
                return Err(Error::Model(format!("line {n}: gene {gene} is listed twice")));
            }
            // a missing value still claims the gene, so a repeat is caught
            values.insert(gene.to_string(), value);
        }
        Ok(Expression { values: values.into_iter().filter_map(|(g, v)| Some((g, v?))).collect() })
    }
}

/// How expression data matches a model's genes; see [`Expression::coverage`].
#[derive(Debug, Clone, PartialEq)]
pub struct Coverage {
    /// The model's genes with a value.
    pub matched: usize,
    /// Genes in the data that the model doesn't have, sorted; ignored.
    pub unknown: Vec<String>,
    /// The model's genes without a value, in model order.
    pub missing: Vec<String>,
}

/// The `q`-quantile of `values` (`0 <= q <= 1`), interpolating linearly
/// between order statistics; `None` if there are no values.
pub(crate) fn quantile(values: impl IntoIterator<Item = f64>, q: f64) -> Option<f64> {
    let mut v: Vec<f64> = values.into_iter().collect();
    if v.is_empty() {
        return None;
    }
    v.sort_by(f64::total_cmp);
    let pos = q.clamp(0.0, 1.0) * (v.len() - 1) as f64;
    let (lo, hi) = (pos.floor() as usize, pos.ceil() as usize);
    Some(v[lo] + (pos - lo as f64) * (v[hi] - v[lo]))
}

/// `|v_j|` as LP terms to minimize, with weight `w`: `w v` or `-w v` for a
/// reaction that runs one way, else `w (p + q)` with `v = p - q` through two
/// added columns.
pub(crate) fn abs_terms(p: &mut crate::FluxProblem, j: usize, w: f64, terms: &mut Vec<(usize, f64)>) {
    let (lb, ub) = p.column_bounds(j);
    if lb >= 0.0 {
        terms.push((j, w));
    } else if ub <= 0.0 {
        terms.push((j, -w));
    } else {
        let fwd = p.add_column(0.0.., 0.0);
        let rev = p.add_column(0.0.., 0.0);
        p.add_row(&[(j, 1.0), (fwd.index(), -1.0), (rev.index(), 1.0)], 0.0);
        terms.push((fwd.index(), w));
        terms.push((rev.index(), w));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_files() {
        let e: Expression = "gene\tvalue\nb1\t2.5\nb2\tNA\n# note\n\nb3\t0\n".parse().unwrap();
        assert_eq!(e.len(), 2);
        assert_eq!(e.get("b1"), Some(2.5));
        assert_eq!(e.get("b2"), None);
        let e: Expression = "b1,1\n\"b2\",3e2\n".parse().unwrap();
        assert_eq!(e.get("b2"), Some(300.0));
        let e: Expression = "b1 1\nb2 2\n".parse().unwrap();
        assert_eq!(e.len(), 2);
        assert!("b1\t1\nb1\t2\n".parse::<Expression>().is_err());
        assert!("b1\t1\nb2\tx\n".parse::<Expression>().is_err());
        assert!("b1\t1\t2\n".parse::<Expression>().is_err());
    }

    #[test]
    fn quantiles() {
        assert_eq!(quantile([3.0, 1.0, 2.0, 4.0], 0.5), Some(2.5));
        assert_eq!(quantile([3.0, 1.0, 2.0], 1.0), Some(3.0));
        assert_eq!(quantile([], 0.5), None);
    }
}
