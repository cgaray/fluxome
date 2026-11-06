//! Chemical formulas: element counts and molar masses.
//!
//! ```
//! use fluxome::formula::Formula;
//!
//! let glucose: Formula = "C6H12O6".parse()?;
//! assert_eq!(glucose.count("C"), 6.0);
//! assert!((glucose.mass().unwrap() - 180.156).abs() < 1e-3);
//! # Ok::<(), fluxome::Error>(())
//! ```
//!
//! Symbols are a capital letter and optional lowercase letters, each
//! followed by an optional count (`C6`, `Fe`, `H0.5`); groups in parentheses
//! may have a count too (`Ca3(PO4)2`). Symbols that aren't elements, such as
//! `R` or `X` for generic groups, are kept: they still balance, but have no
//! mass.

use std::collections::BTreeMap;
use std::fmt;
use std::str::FromStr;

use crate::Error;

/// Element counts of a formula.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Formula {
    elements: BTreeMap<String, f64>,
}

impl Formula {
    /// The count of one element (0 if absent).
    pub fn count(&self, element: &str) -> f64 {
        self.elements.get(element).copied().unwrap_or(0.0)
    }

    /// `(element, count)` in alphabetical order, nonzero counts only.
    pub fn iter(&self) -> impl Iterator<Item = (&str, f64)> {
        self.elements.iter().filter(|(_, n)| **n != 0.0).map(|(e, &n)| (e.as_str(), n))
    }

    pub fn is_empty(&self) -> bool {
        self.iter().next().is_none()
    }

    /// Molar mass in g/mol; `None` if a symbol isn't an element.
    pub fn mass(&self) -> Option<f64> {
        self.iter().map(|(e, n)| atomic_mass(e).map(|m| m * n)).sum()
    }

    /// Adds `factor` times `other`: summing `coefficient * formula` over a
    /// reaction's metabolites gives its imbalance.
    pub fn add_scaled(&mut self, other: &Formula, factor: f64) {
        for (e, n) in other.iter() {
            *self.elements.entry(e.to_string()).or_insert(0.0) += factor * n;
        }
    }

    /// Drops counts smaller than `tolerance` in magnitude.
    pub fn trimmed(mut self, tolerance: f64) -> Formula {
        self.elements.retain(|_, n| n.abs() > tolerance);
        self
    }
}

impl FromStr for Formula {
    type Err = Error;

    fn from_str(s: &str) -> Result<Formula, Error> {
        let bad = |message: &str| Error::Model(format!("formula {s:?}: {message}"));
        let chars: Vec<char> = s.trim().chars().collect();
        let mut stack: Vec<BTreeMap<String, f64>> = vec![BTreeMap::new()];
        let mut i = 0;
        let count = |i: &mut usize| -> Result<f64, Error> {
            let start = *i;
            while *i < chars.len() && (chars[*i].is_ascii_digit() || chars[*i] == '.') {
                *i += 1;
            }
            if start == *i {
                return Ok(1.0);
            }
            chars[start..*i].iter().collect::<String>().parse().map_err(|_| bad("bad count"))
        };
        while i < chars.len() {
            match chars[i] {
                c if c.is_ascii_uppercase() => {
                    let start = i;
                    i += 1;
                    while i < chars.len() && chars[i].is_ascii_lowercase() {
                        i += 1;
                    }
                    let symbol: String = chars[start..i].iter().collect();
                    let n = count(&mut i)?;
                    *stack.last_mut().expect("nonempty").entry(symbol).or_insert(0.0) += n;
                }
                '(' | '[' => {
                    stack.push(BTreeMap::new());
                    i += 1;
                }
                ')' | ']' => {
                    i += 1;
                    let n = count(&mut i)?;
                    let group = stack.pop().expect("nonempty");
                    let outer = stack.last_mut().ok_or_else(|| bad("unbalanced parentheses"))?;
                    for (e, k) in group {
                        *outer.entry(e).or_insert(0.0) += k * n;
                    }
                }
                c => return Err(bad(&format!("unexpected {c:?}"))),
            }
        }
        if stack.len() != 1 {
            return Err(bad("unbalanced parentheses"));
        }
        Ok(Formula { elements: stack.pop().expect("one") })
    }
}

impl fmt::Display for Formula {
    /// Hill order: C, then H, then the rest alphabetically.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut items: Vec<(&str, f64)> = self.iter().collect();
        let rank = |e: &str| match e {
            "C" => 0,
            "H" => 1,
            _ => 2,
        };
        items.sort_by(|a, b| rank(a.0).cmp(&rank(b.0)).then(a.0.cmp(b.0)));
        for (e, n) in items {
            if n == 1.0 {
                write!(f, "{e}")?;
            } else {
                write!(f, "{e}{n}")?;
            }
        }
        Ok(())
    }
}

/// Standard atomic weight in g/mol (IUPAC, abridged), for the elements
/// that occur in metabolic models.
pub fn atomic_mass(element: &str) -> Option<f64> {
    Some(match element {
        "H" => 1.008,
        "He" => 4.0026,
        "Li" => 6.94,
        "B" => 10.81,
        "C" => 12.011,
        "N" => 14.007,
        "O" => 15.999,
        "F" => 18.998,
        "Na" => 22.990,
        "Mg" => 24.305,
        "Al" => 26.982,
        "Si" => 28.085,
        "P" => 30.974,
        "S" => 32.06,
        "Cl" => 35.45,
        "K" => 39.098,
        "Ca" => 40.078,
        "V" => 50.942,
        "Cr" => 51.996,
        "Mn" => 54.938,
        "Fe" => 55.845,
        "Co" => 58.933,
        "Ni" => 58.693,
        "Cu" => 63.546,
        "Zn" => 65.38,
        "As" => 74.922,
        "Se" => 78.971,
        "Br" => 79.904,
        "Rb" => 85.468,
        "Sr" => 87.62,
        "Mo" => 95.95,
        "Cd" => 112.41,
        "Sn" => 118.71,
        "I" => 126.90,
        "Cs" => 132.91,
        "Ba" => 137.33,
        "W" => 183.84,
        "Hg" => 200.59,
        "Pb" => 207.2,
        _ => return None,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_and_weighs() {
        let atp: Formula = "C10H12N5O13P3".parse().unwrap();
        assert_eq!(atp.count("P"), 3.0);
        assert!((atp.mass().unwrap() - 503.15).abs() < 0.01);
        let f: Formula = "Ca3(PO4)2".parse().unwrap();
        assert_eq!((f.count("Ca"), f.count("P"), f.count("O")), (3.0, 2.0, 8.0));
        let r: Formula = "C5H7O2R".parse().unwrap();
        assert_eq!(r.count("R"), 1.0);
        assert_eq!(r.mass(), None);
        assert!("C6H12O6)".parse::<Formula>().is_err());
        assert!("c6".parse::<Formula>().is_err());
        assert_eq!("H2OC".parse::<Formula>().unwrap().to_string(), "CH2O");
    }

    #[test]
    fn imbalance() {
        // atp + h2o -> adp + pi + h
        let mut sum = Formula::default();
        for (f, c) in [("C10H12N5O13P3", -1.0), ("H2O", -1.0), ("C10H12N5O10P2", 1.0), ("HO4P", 1.0), ("H", 1.0)] {
            sum.add_scaled(&f.parse().unwrap(), c);
        }
        let sum = sum.trimmed(1e-9);
        assert!(sum.is_empty(), "{sum}");
    }
}
