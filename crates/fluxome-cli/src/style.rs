//! Terminal output: ANSI styles (off when not a terminal, with `NO_COLOR`,
//! or `--color never`) and aligned tables.

/// Paints text when color is on.
#[derive(Clone, Copy)]
pub struct Style {
    pub color: bool,
}

impl Style {
    fn paint(self, code: &str, s: &str) -> String {
        if self.color { format!("\x1b[{code}m{s}\x1b[0m") } else { s.to_string() }
    }

    pub fn bold(self, s: &str) -> String {
        self.paint("1", s)
    }

    pub fn dim(self, s: &str) -> String {
        self.paint("2", s)
    }

    pub fn red(self, s: &str) -> String {
        self.paint("1;31", s)
    }

    pub fn yellow(self, s: &str) -> String {
        self.paint("1;33", s)
    }

    pub fn green(self, s: &str) -> String {
        self.paint("32", s)
    }

    pub fn cyan(self, s: &str) -> String {
        self.paint("36", s)
    }
}

/// A number for people: four decimals, `0` for values that round to zero,
/// `∞` for infinities.
pub fn num(x: f64) -> String {
    if x.is_infinite() {
        return if x > 0.0 { "∞".into() } else { "-∞".into() };
    }
    if x.abs() < 5e-5 {
        return "0".into();
    }
    format!("{x:.4}")
}

/// A number in running text: no trailing zeros (`10`, `8.39`).
pub fn short(x: f64) -> String {
    if x.is_infinite() {
        return num(x);
    }
    let s = format!("{x:.4}");
    s.trim_end_matches('0').trim_end_matches('.').to_string()
}

/// `label  value` lines with the labels padded to the same width.
pub fn fields(style: Style, rows: &[(&str, String)]) -> String {
    let width = rows.iter().map(|(l, _)| l.chars().count()).max().unwrap_or(0);
    rows.iter().map(|(l, v)| format!("  {}  {v}\n", style.dim(&format!("{l:<width$}")))).collect()
}

#[derive(Clone, Copy, PartialEq)]
pub enum Align {
    Left,
    Right,
}

/// Columns of cells, each cell already styled; widths are measured on the
/// text without escape codes.
pub struct Table {
    header: Vec<(String, Align)>,
    rows: Vec<Vec<String>>,
}

fn visible_width(s: &str) -> usize {
    let mut width = 0;
    let mut escape = false;
    for c in s.chars() {
        match (escape, c) {
            (false, '\x1b') => escape = true,
            (true, 'm') => escape = false,
            (true, _) => {}
            (false, _) => width += 1,
        }
    }
    width
}

impl Table {
    pub fn new(header: &[(&str, Align)]) -> Table {
        Table { header: header.iter().map(|(h, a)| (h.to_string(), *a)).collect(), rows: Vec::new() }
    }

    pub fn row(&mut self, cells: Vec<String>) {
        self.rows.push(cells);
    }

    pub fn render(&self, style: Style) -> String {
        let n = self.header.len();
        let mut widths: Vec<usize> = self.header.iter().map(|(h, _)| h.chars().count()).collect();
        for row in &self.rows {
            for (w, cell) in widths.iter_mut().zip(row) {
                *w = (*w).max(visible_width(cell));
            }
        }
        let line = |cells: Vec<String>| {
            let mut out = String::from("  ");
            for (k, cell) in cells.iter().enumerate() {
                let pad = " ".repeat(widths[k].saturating_sub(visible_width(cell)));
                let last = k + 1 == n;
                match self.header[k].1 {
                    Align::Left if last => out.push_str(cell),
                    Align::Left => out.push_str(&format!("{cell}{pad}")),
                    Align::Right => out.push_str(&format!("{pad}{cell}")),
                }
                if !last {
                    out.push_str("   ");
                }
            }
            out.trim_end().to_string() + "\n"
        };
        let mut out = line(self.header.iter().map(|(h, _)| style.dim(h)).collect());
        for row in &self.rows {
            out.push_str(&line(row.clone()));
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_and_tables() {
        assert_eq!(num(0.873921506968), "0.8739");
        assert_eq!(num(-9.999999989), "-10.0000");
        assert_eq!(num(1e-7), "0");
        assert_eq!(num(f64::NEG_INFINITY), "-∞");
        assert_eq!(short(10.0), "10");
        assert_eq!(short(8.39), "8.39");
        assert_eq!(fields(Style { color: false }, &[("a", "1".into()), ("long", "2".into())]), "  a     1\n  long  2\n");
        let mut t = Table::new(&[("reaction", Align::Left), ("flux", Align::Right)]);
        t.row(vec!["PGK".into(), num(-16.02)]);
        t.row(vec!["EX_glc__D_e".into(), num(-10.0)]);
        let style = Style { color: true };
        assert_eq!(visible_width(&style.red("abc")), 3);
        assert_eq!(
            t.render(Style { color: false }),
            "  reaction          flux\n  PGK           -16.0200\n  EX_glc__D_e   -10.0000\n"
        );
    }
}
