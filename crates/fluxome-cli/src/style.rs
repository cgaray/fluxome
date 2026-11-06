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

/// Text rows of a band plot.
const PLOT_ROWS: usize = 10;

/// A band plot: at each `x`, a bar from `lo` to `hi` (half-row resolution
/// with `▀` and `▄`), or nothing where the band is `None`. The y axis starts
/// at 0 or the lowest `lo`.
pub fn band_plot(style: Style, band: &[(f64, Option<(f64, f64)>)], y_name: &str, x_name: &str) -> String {
    let ranges: Vec<(f64, f64)> = band.iter().filter_map(|b| b.1).collect();
    let (Some(first), Some(last)) = (band.first(), band.last()) else { return String::new() };
    if ranges.is_empty() {
        return String::new();
    }
    let low = ranges.iter().map(|r| r.0).fold(0.0, f64::min);
    let mut high = ranges.iter().map(|r| r.1).fold(f64::NEG_INFINITY, f64::max);
    if high - low < 1e-12 {
        high = low + 1.0;
    }
    let halves = 2 * PLOT_ROWS;
    let step = (high - low) / halves as f64;
    // the half-rows each point fills, from the bottom
    let cells: Vec<Option<(usize, usize)>> = band
        .iter()
        .map(|b| {
            b.1.map(|(lo, hi)| {
                let at = |k: f64| k.clamp(0.0, (halves - 1) as f64) as usize;
                let bottom = at(((lo - low) / step + 1e-9).floor());
                (bottom, at(((hi - low) / step - 1e-9).ceil() - 1.0).max(bottom))
            })
        })
        .collect();
    let width = if band.len() <= 30 { 2 } else { 1 };
    let labels = [num(high), num(low)];
    let pad = labels.iter().map(|l| l.chars().count()).max().unwrap_or(0);
    let mut out = format!("  {}\n", style.dim(&format!("{:>pad$}   {y_name}", "")));
    for row in (0..PLOT_ROWS).rev() {
        let (upper, lower) = (2 * row + 1, 2 * row);
        let line: String = cells
            .iter()
            .map(|c| {
                let filled = |k: usize| c.is_some_and(|(a, b)| a <= k && k <= b);
                let glyph = match (filled(upper), filled(lower)) {
                    (true, true) => "█",
                    (true, false) => "▀",
                    (false, true) => "▄",
                    (false, false) => " ",
                };
                glyph.repeat(width)
            })
            .collect();
        let label = match row {
            r if r + 1 == PLOT_ROWS => &labels[0],
            0 => &labels[1],
            _ => "",
        };
        let tick = if label.is_empty() { "│" } else { "┤" };
        out += &format!("  {} {}{}\n", style.dim(&format!("{label:>pad$} {tick}")), style.cyan(&line).trim_end(), "");
    }
    let span = width * band.len();
    out += &format!("  {}\n", style.dim(&format!("{:>pad$} └{}", "", "─".repeat(span))));
    let (from, to) = (num(first.0), num(last.0));
    let gap = (span + 1).saturating_sub(from.chars().count() + to.chars().count()).max(1);
    out += &format!("  {}\n", style.dim(&format!("{:>pad$}  {from}{}{to}", "", " ".repeat(gap))));
    out += &format!("  {}\n", style.dim(&format!("{:>pad$}  {x_name:^span$}", "")));
    out
}

/// A heat map of `grid[i][j]` (rows: values of the first axis; columns: of
/// the second), shaded from `░` to `█` by fraction of the largest value;
/// `·` where there is no value.
pub fn heat_map(
    style: Style,
    grid: &[Vec<Option<f64>>],
    rows: &[f64],
    columns: &[f64],
    row_name: &str,
    column_name: &str,
) -> String {
    const SHADES: [&str; 5] = [" ", "░", "▒", "▓", "█"];
    let high = grid.iter().flatten().flatten().copied().filter(|v| v.is_finite()).fold(0.0, f64::max);
    let labels: Vec<String> = rows.iter().map(|&v| num(v)).collect();
    let pad = labels.iter().map(|l| l.chars().count()).max().unwrap_or(0).max(row_name.chars().count());
    let mut out = format!("  {}\n", style.dim(&format!("{row_name:>pad$}")));
    for (label, row) in labels.iter().zip(grid) {
        let line: String = row
            .iter()
            .map(|v| match v {
                None => style.dim("· "),
                Some(v) if !v.is_finite() => "██".into(),
                Some(v) => {
                    let k = if high > 0.0 { ((v / high) * 4.0).round().clamp(0.0, 4.0) as usize } else { 0 };
                    let k = if *v > 1e-9 && k == 0 { 1 } else { k };
                    style.cyan(&SHADES[k].repeat(2))
                }
            })
            .collect();
        out += &format!("  {} {line}\n", style.dim(&format!("{label:>pad$} │")));
    }
    let span = 2 * columns.len();
    out += &format!("  {}\n", style.dim(&format!("{:>pad$} └{}", "", "─".repeat(span))));
    let (from, to) =
        (columns.first().map_or_else(String::new, |&v| num(v)), columns.last().map_or_else(String::new, |&v| num(v)));
    let gap = (span + 1).saturating_sub(from.chars().count() + to.chars().count()).max(1);
    out += &format!("  {}\n", style.dim(&format!("{:>pad$}  {from}{}{to}", "", " ".repeat(gap))));
    out += &format!("  {}\n", style.dim(&format!("{:>pad$}  {column_name:^span$}", "")));
    let legend = format!("░ low  █ {}  · infeasible", num(high));
    out += &format!("\n  {}\n", style.dim(&legend));
    out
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
        // a full bar, a half-height one, and an infeasible point
        let plot = band_plot(Style { color: false }, &[(0.0, Some((0.0, 2.0))), (1.0, Some((0.0, 1.0))), (2.0, None)], "y", "x");
        let lines: Vec<&str> = plot.lines().collect();
        assert_eq!(lines[1], "  2.0000 ┤ ██");
        assert_eq!(lines[6], "         │ ████");
        assert_eq!(lines[10], "       0 ┤ ████");
        assert_eq!(lines[12], "          0 2.0000");
        assert_eq!(
            t.render(Style { color: false }),
            "  reaction          flux\n  PGK           -16.0200\n  EX_glc__D_e   -10.0000\n"
        );
    }
}
