//! Gene-reaction rules: boolean expressions over gene ids, as written in
//! COBRA models (`b0001 and (b0002 or b0003)`; `&`/`|` also accepted). `and`
//! binds tighter than `or`.
//!
//! Rules are stored with genes resolved to indices into [`crate::Model::genes`],
//! and evaluated two ways: boolean (is the reaction active given a set of
//! knocked-out genes) and numeric (combine per-gene values, e.g. expression,
//! with `and` = min and `or` = sum or max).

/// A parsed rule. `Gene` holds an index into the model's gene list.
#[derive(Debug, Clone, PartialEq)]
pub enum Gpr {
    Gene(usize),
    And(Vec<Gpr>),
    Or(Vec<Gpr>),
}

/// A rule over gene names, before genes are resolved to indices.
#[derive(Debug, Clone, PartialEq)]
pub enum Expr {
    Gene(String),
    And(Vec<Expr>),
    Or(Vec<Expr>),
}

#[derive(Debug, Clone, PartialEq)]
enum Token {
    LParen,
    RParen,
    And,
    Or,
    Name(String),
}

fn tokenize(rule: &str) -> Result<Vec<Token>, String> {
    let mut tokens = Vec::new();
    let mut word = String::new();
    let flush = |word: &mut String, tokens: &mut Vec<Token>| {
        if word.is_empty() {
            return;
        }
        tokens.push(match word.to_ascii_lowercase().as_str() {
            "and" => Token::And,
            "or" => Token::Or,
            _ => Token::Name(word.clone()),
        });
        word.clear();
    };
    let mut chars = rule.chars().peekable();
    while let Some(c) = chars.next() {
        match c {
            '(' | ')' | '&' | '|' => {
                flush(&mut word, &mut tokens);
                // `&&` and `||` are accepted as `&` and `|`
                if matches!(c, '&' | '|') && chars.peek() == Some(&c) {
                    chars.next();
                }
                tokens.push(match c {
                    '(' => Token::LParen,
                    ')' => Token::RParen,
                    '&' => Token::And,
                    _ => Token::Or,
                });
            }
            c if c.is_whitespace() => flush(&mut word, &mut tokens),
            c => word.push(c),
        }
    }
    flush(&mut word, &mut tokens);
    if tokens.iter().any(|t| matches!(t, Token::Name(n) if n.eq_ignore_ascii_case("not"))) {
        return Err("`not` is not supported".into());
    }
    Ok(tokens)
}

struct Parser {
    tokens: Vec<Token>,
    pos: usize,
}

impl Parser {
    fn peek(&self) -> Option<&Token> {
        self.tokens.get(self.pos)
    }

    fn or(&mut self) -> Result<Expr, String> {
        let mut terms = vec![self.and()?];
        while self.peek() == Some(&Token::Or) {
            self.pos += 1;
            terms.push(self.and()?);
        }
        Ok(flatten(terms, false))
    }

    fn and(&mut self) -> Result<Expr, String> {
        let mut terms = vec![self.atom()?];
        while self.peek() == Some(&Token::And) {
            self.pos += 1;
            terms.push(self.atom()?);
        }
        Ok(flatten(terms, true))
    }

    fn atom(&mut self) -> Result<Expr, String> {
        let token = self.tokens.get(self.pos).cloned();
        self.pos += 1;
        match token {
            Some(Token::Name(name)) => Ok(Expr::Gene(name)),
            Some(Token::LParen) => {
                let e = self.or()?;
                if self.peek() != Some(&Token::RParen) {
                    return Err("unbalanced parentheses".into());
                }
                self.pos += 1;
                Ok(e)
            }
            Some(t) => Err(format!("unexpected {t:?}")),
            None => Err("unexpected end of rule".into()),
        }
    }
}

/// Builds an `And`/`Or` node, merging nested nodes of the same kind
/// (`a and (b and c)` becomes `and[a, b, c]`).
fn flatten(terms: Vec<Expr>, and: bool) -> Expr {
    if terms.len() == 1 {
        return terms.into_iter().next().unwrap();
    }
    let mut out = Vec::with_capacity(terms.len());
    for t in terms {
        match t {
            Expr::And(xs) if and => out.extend(xs),
            Expr::Or(xs) if !and => out.extend(xs),
            t => out.push(t),
        }
    }
    if and { Expr::And(out) } else { Expr::Or(out) }
}

impl Expr {
    /// Parses a rule. An empty rule gives `None`.
    pub fn parse(rule: &str) -> Result<Option<Expr>, String> {
        let tokens = tokenize(rule)?;
        if tokens.is_empty() {
            return Ok(None);
        }
        let mut p = Parser { tokens, pos: 0 };
        let e = p.or()?;
        if p.pos != p.tokens.len() {
            return Err(format!("unexpected {:?}", p.tokens[p.pos]));
        }
        Ok(Some(e))
    }

    /// Resolves gene names to indices with `index`, which may add genes.
    pub fn resolve(&self, index: &mut impl FnMut(&str) -> usize) -> Gpr {
        match self {
            Expr::Gene(g) => Gpr::Gene(index(g)),
            Expr::And(xs) => Gpr::And(xs.iter().map(|x| x.resolve(index)).collect()),
            Expr::Or(xs) => Gpr::Or(xs.iter().map(|x| x.resolve(index)).collect()),
        }
    }
}

impl Gpr {
    /// Whether the rule holds when `active(gene)` says which genes are present.
    pub fn is_active(&self, active: &impl Fn(usize) -> bool) -> bool {
        match self {
            Gpr::Gene(g) => active(*g),
            Gpr::And(xs) => xs.iter().all(|x| x.is_active(active)),
            Gpr::Or(xs) => xs.iter().any(|x| x.is_active(active)),
        }
    }

    /// Combines per-gene values: `and` with `and_op`, `or` with `or_op`.
    /// `value(gene)` returning `None` drops that gene from its `and`/`or`;
    /// a node whose terms are all dropped is `None`.
    pub fn eval(
        &self,
        value: &impl Fn(usize) -> Option<f64>,
        and_op: fn(f64, f64) -> f64,
        or_op: fn(f64, f64) -> f64,
    ) -> Option<f64> {
        match self {
            Gpr::Gene(g) => value(*g),
            Gpr::And(xs) => xs.iter().filter_map(|x| x.eval(value, and_op, or_op)).reduce(and_op),
            Gpr::Or(xs) => xs.iter().filter_map(|x| x.eval(value, and_op, or_op)).reduce(or_op),
        }
    }

    /// Gene indices in order of first appearance, without duplicates.
    pub fn genes(&self) -> Vec<usize> {
        fn walk(g: &Gpr, out: &mut Vec<usize>) {
            match g {
                Gpr::Gene(i) => {
                    if !out.contains(i) {
                        out.push(*i)
                    }
                }
                Gpr::And(xs) | Gpr::Or(xs) => xs.iter().for_each(|x| walk(x, out)),
            }
        }
        let mut out = Vec::new();
        walk(self, &mut out);
        out
    }

    /// Writes the rule in COBRA syntax, naming genes with `name`.
    pub fn to_string_with(&self, name: &impl Fn(usize) -> String) -> String {
        fn write(g: &Gpr, name: &impl Fn(usize) -> String, nested: bool) -> String {
            let join = |xs: &[Gpr], op: &str| {
                let s = xs.iter().map(|x| write(x, name, true)).collect::<Vec<_>>().join(op);
                if nested { format!("({s})") } else { s }
            };
            match g {
                Gpr::Gene(i) => name(*i),
                Gpr::And(xs) => join(xs, " and "),
                Gpr::Or(xs) => join(xs, " or "),
            }
        }
        write(self, name, false)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn g(s: &str) -> Expr {
        Expr::Gene(s.into())
    }

    #[test]
    fn precedence_and_flattening() {
        let e = Expr::parse("a or b and c or (d or e)").unwrap().unwrap();
        assert_eq!(e, Expr::Or(vec![g("a"), Expr::And(vec![g("b"), g("c")]), g("d"), g("e")]));
        assert_eq!(Expr::parse("a && (b & c)").unwrap().unwrap(), Expr::And(vec![g("a"), g("b"), g("c")]));
        assert_eq!(Expr::parse("  ").unwrap(), None);
        assert!(Expr::parse("(a or b").is_err());
        assert!(Expr::parse("a or").is_err());
        assert!(Expr::parse("not a").is_err());
    }

    #[test]
    fn evaluation() {
        let names = ["a", "b", "c"];
        let e = Expr::parse("a and (b or c)").unwrap().unwrap();
        let gpr = e.resolve(&mut |n| names.iter().position(|x| *x == n).unwrap());
        assert!(gpr.is_active(&|_| true));
        assert!(gpr.is_active(&|i| i != 1));
        assert!(!gpr.is_active(&|i| i == 0));
        let v = [2.0, 3.0, 4.0];
        assert_eq!(gpr.eval(&|i| Some(v[i]), f64::min, |a, b| a + b), Some(2.0));
        assert_eq!(gpr.eval(&|i| (i != 0).then(|| v[i]), f64::min, |a, b| a + b), Some(7.0));
        assert_eq!(gpr.to_string_with(&|i| names[i].to_string()), "a and (b or c)");
    }
}
