//! Decoy discrimination with SHT residual-twist observables.
//!
//! The scoring hypothesis: better structural models sit closer to the native
//! backbone in SHT space. The primary observable is the absolute gap between
//! a model's windowed residual helical fraction and the native's, with a
//! negative Spearman rank correlation against TM-score as the predeclared
//! verdict. Everything is computed from coordinates; no labels leak into
//! the scores.

use shtdna::sht::bootstrap::{BootstrapInterval, BootstrapSettings, paired_percentile_ci};

/// Spearman rank correlation with average-tie ranks.
///
/// Returns NaN for constant inputs so the bootstrap gate fails closed
/// rather than reporting a spurious perfect correlation.
pub fn spearman(xs: &[f64], ys: &[f64]) -> f64 {
    if xs.len() != ys.len() || xs.len() < 3 {
        return f64::NAN;
    }
    if xs.iter().any(|v| !v.is_finite()) || ys.iter().any(|v| !v.is_finite()) {
        return f64::NAN;
    }
    let rank = |values: &[f64]| {
        let mut order: Vec<usize> = (0..values.len()).collect();
        order.sort_by(|&a, &b| values[a].total_cmp(&values[b]));
        let mut ranks = vec![0.0; values.len()];
        let mut i = 0;
        while i < order.len() {
            let mut j = i;
            while j + 1 < order.len() && values[order[j + 1]] == values[order[i]] {
                j += 1;
            }
            let average = (i + j) as f64 / 2.0 + 1.0;
            for k in i..=j {
                ranks[order[k]] = average;
            }
            i = j + 1;
        }
        ranks
    };
    let rx = rank(xs);
    let ry = rank(ys);
    let n = xs.len() as f64;
    let mean = (n + 1.0) / 2.0;
    let mut numerator = 0.0;
    let mut denominator_x = 0.0;
    let mut denominator_y = 0.0;
    for i in 0..xs.len() {
        numerator += (rx[i] - mean) * (ry[i] - mean);
        denominator_x += (rx[i] - mean).powi(2);
        denominator_y += (ry[i] - mean).powi(2);
    }
    if denominator_x <= 0.0 || denominator_y <= 0.0 {
        return f64::NAN;
    }
    numerator / (denominator_x * denominator_y).sqrt()
}

fn pairs_spearman(pairs: &[(f64, f64)]) -> f64 {
    let (xs, ys): (Vec<f64>, Vec<f64>) = pairs.iter().copied().unzip();
    spearman(&xs, &ys)
}

/// Spearman correlation with a deterministic bootstrap interval.
pub fn spearman_ci(
    xs: &[f64],
    ys: &[f64],
    settings: BootstrapSettings,
) -> Result<BootstrapInterval, String> {
    if xs.len() != ys.len() {
        return Err("spearman needs matched pairs".into());
    }
    let pairs: Vec<(f64, f64)> = xs.iter().copied().zip(ys.iter().copied()).collect();
    paired_percentile_ci(&pairs, pairs_spearman, settings)
}

/// Verdict on one correlation interval against a predeclared direction.
///
/// `expect_negative` encodes the hypothesis (SHT distance shrinks as
/// TM-score grows). Only a confidence interval strictly on the expected
/// side counts as support; anything touching or crossing zero is
/// inconclusive, never negative evidence.
pub fn verdict(interval: &BootstrapInterval, expect_negative: bool) -> &'static str {
    if expect_negative {
        if interval.upper < 0.0 {
            "supports"
        } else {
            "inconclusive"
        }
    } else if interval.lower > 0.0 {
        "supports"
    } else {
        "inconclusive"
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn perfect_monotone_ranks_give_unit_correlation() {
        let xs = [1.0, 2.0, 3.0, 4.0, 5.0];
        let ys = [2.0, 4.0, 6.0, 8.0, 10.0];
        assert!((spearman(&xs, &ys) - 1.0).abs() < 1e-12);
        let ys_rev = [10.0, 8.0, 6.0, 4.0, 2.0];
        assert!((spearman(&xs, &ys_rev) + 1.0).abs() < 1e-12);
    }

    #[test]
    fn ties_use_average_ranks() {
        let xs = [1.0, 2.0, 2.0, 4.0];
        let ys = [1.0, 2.0, 3.0, 4.0];
        let rho = spearman(&xs, &ys);
        assert!(rho > 0.9 && rho < 1.0, "rho={rho}");
    }

    #[test]
    fn constant_inputs_fail_closed() {
        let xs = [1.0, 1.0, 1.0, 1.0];
        let ys = [1.0, 2.0, 3.0, 4.0];
        assert!(spearman(&xs, &ys).is_nan());
        assert!(spearman(&[1.0, 2.0], &[1.0, 2.0]).is_nan());
        assert!(spearman(&[1.0, 2.0, f64::NAN], &[1.0, 2.0, 3.0]).is_nan());
    }

    #[test]
    fn bootstrap_interval_covers_strong_correlation() {
        let xs: Vec<f64> = (0..30).map(|i| i as f64).collect();
        let ys: Vec<f64> = xs.iter().map(|x| x * 2.0 + (x % 3.0) * 0.1).collect();
        let interval = spearman_ci(
            &xs,
            &ys,
            BootstrapSettings {
                resamples: 500,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(interval.lower > 0.9, "lower={}", interval.lower);
        assert_eq!(verdict(&interval, false), "supports");
        assert_eq!(verdict(&interval, true), "inconclusive");
    }
}
