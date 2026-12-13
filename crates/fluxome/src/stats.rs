//! Descriptive statistics for finite observations.

/// Neumaier summation keeps low-order terms lost when adding unlike magnitudes.
fn sum(values: impl Iterator<Item = f64>) -> f64 {
    let (mut total, mut correction) = (0.0_f64, 0.0);
    for x in values {
        let next = total + x;
        correction += if total.abs() >= x.abs() { (total - next) + x } else { (x - next) + total };
        total = next;
    }
    total + correction
}

pub(crate) fn mean(values: &[f64]) -> f64 {
    if values.is_empty() {
        return f64::NAN;
    }
    let n = values.len() as f64;
    let total = sum(values.iter().copied());
    if total.is_finite() {
        return total / n;
    }
    // A finite average can have an overflowing sum. Scale by a power of two
    // to keep the intermediate terms exact for normal-sized observations.
    let scale = values.len().next_power_of_two() as f64;
    sum(values.iter().map(|x| x / scale)) / n * scale
}

pub(crate) fn std_dev(values: &[f64]) -> f64 {
    if values.len() < 2 {
        return f64::NAN;
    }
    let (lo, hi) = values.iter().fold((values[0], values[0]), |(lo, hi), &x| (lo.min(x), hi.max(x)));
    if lo == hi {
        return 0.0;
    }
    // Center before averaging so a small spread survives a large offset.
    // Scale to [-1, 1] before squaring to avoid overflow and underflow.
    let center = lo.midpoint(hi);
    let scale = (hi - center).max(center - lo);
    let scaled = values.iter().map(|x| (x - center) / scale);
    let avg = sum(scaled.clone()) / values.len() as f64;
    let squares = sum(scaled.map(|x| (x - avg).powi(2)));
    scale * (squares / (values.len() - 1) as f64).sqrt()
}

/// Linear interpolation between order statistics, for q in [0, 1].
pub(crate) fn quantile(values: impl IntoIterator<Item = f64>, q: f64) -> Option<f64> {
    let mut v: Vec<_> = values.into_iter().collect();
    if v.is_empty() {
        return None;
    }
    v.sort_by(f64::total_cmp);
    let pos = q * (v.len() - 1) as f64;
    let (a, b) = (v[pos.floor() as usize], v[pos.ceil() as usize]);
    let t = pos.fract();
    // The difference can overflow for endpoints of opposite signs.
    Some(if t == 0.5 {
        a.midpoint(b)
    } else if !(b - a).is_finite() {
        (1.0 - t) * a + t * b
    } else if t < 0.5 {
        a + t * (b - a)
    } else {
        b - (1.0 - t) * (b - a)
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quantiles() {
        assert_eq!(quantile([3.0, 1.0, 2.0, 4.0], 0.5), Some(2.5));
        assert_eq!(quantile([3.0, 1.0, 2.0], 1.0), Some(3.0));
        assert_eq!(quantile([-1e16, 1e16 + 2.0], 0.5), Some(1.0));
        assert_eq!(quantile([-1e308, 1e308], 0.25), Some(-5e307));
        assert_eq!(quantile([], 0.5), None);
    }
}
