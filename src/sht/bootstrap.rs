//! Deterministic non-parametric bootstrap intervals for SHT summaries.
//!
//! The routines operate on already-defined per-structure, per-slice, or
//! per-window observables.  They do not choose a scientific threshold; they
//! only make sampling uncertainty explicit and reproducible.

/// Controls for a bootstrap interval.
#[derive(Clone, Copy, Debug)]
pub struct BootstrapSettings {
    pub resamples: usize,
    pub seed: u64,
    pub confidence: f64,
}

impl Default for BootstrapSettings {
    fn default() -> Self {
        Self {
            resamples: 5_000,
            seed: 20_261_116,
            confidence: 0.95,
        }
    }
}

/// Point estimate and percentile interval for one observable.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BootstrapInterval {
    pub estimate: f64,
    pub lower: f64,
    pub upper: f64,
}

/// Bootstrap a statistic over the supplied independent observations.
pub fn percentile_ci(
    values: &[f64],
    statistic: fn(&[f64]) -> f64,
    settings: BootstrapSettings,
) -> Result<BootstrapInterval, String> {
    validate(values, settings)?;
    let estimate = statistic(values);
    if !estimate.is_finite() {
        return Err("statistic returned a non-finite estimate".into());
    }
    let mut rng = settings.seed;
    let mut sample = vec![0.0; values.len()];
    let mut estimates = Vec::with_capacity(settings.resamples);
    for _ in 0..settings.resamples {
        for value in &mut sample {
            *value = values[next_index(&mut rng, values.len())];
        }
        let value = statistic(&sample);
        if !value.is_finite() {
            return Err("statistic returned a non-finite bootstrap value".into());
        }
        estimates.push(value);
    }
    estimates.sort_by(f64::total_cmp);
    let alpha = (1.0 - settings.confidence) / 2.0;
    Ok(BootstrapInterval {
        estimate,
        lower: quantile(&estimates, alpha),
        upper: quantile(&estimates, 1.0 - alpha),
    })
}

/// Bootstrap a statistic over paired observations, resampling pairs together.
///
/// Use for correlations and other two-sample statistics where the pairing
/// carries the information. Deterministic in the seed, like `percentile_ci`.
pub fn paired_percentile_ci(
    pairs: &[(f64, f64)],
    statistic: fn(&[(f64, f64)]) -> f64,
    settings: BootstrapSettings,
) -> Result<BootstrapInterval, String> {
    if pairs.len() < 3 {
        return Err("paired bootstrap needs at least three pairs".into());
    }
    if pairs.iter().any(|(x, y)| !x.is_finite() || !y.is_finite()) {
        return Err("bootstrap observations must be finite".into());
    }
    if settings.resamples < 100 {
        return Err("bootstrap requires at least 100 resamples".into());
    }
    if !(settings.confidence.is_finite() && 0.0 < settings.confidence && settings.confidence < 1.0)
    {
        return Err("bootstrap confidence must lie strictly between zero and one".into());
    }
    let estimate = statistic(pairs);
    if !estimate.is_finite() {
        return Err("statistic returned a non-finite estimate".into());
    }
    let mut rng = settings.seed;
    let mut sample = vec![(0.0, 0.0); pairs.len()];
    let mut estimates = Vec::with_capacity(settings.resamples);
    for _ in 0..settings.resamples {
        for slot in &mut sample {
            *slot = pairs[next_index(&mut rng, pairs.len())];
        }
        let value = statistic(&sample);
        if !value.is_finite() {
            return Err("statistic returned a non-finite bootstrap value".into());
        }
        estimates.push(value);
    }
    estimates.sort_by(f64::total_cmp);
    let alpha = (1.0 - settings.confidence) / 2.0;
    Ok(BootstrapInterval {
        estimate,
        lower: quantile(&estimates, alpha),
        upper: quantile(&estimates, 1.0 - alpha),
    })
}

/// Bootstrap a mean.
pub fn mean_ci(values: &[f64], settings: BootstrapSettings) -> Result<BootstrapInterval, String> {
    percentile_ci(values, mean, settings)
}

/// Bootstrap a median.
pub fn median_ci(values: &[f64], settings: BootstrapSettings) -> Result<BootstrapInterval, String> {
    percentile_ci(values, median, settings)
}

/// Bootstrap a maximum.  This is intentionally exposed because max `K(h)`
/// is a required diagnostic, even though its interval is usually wider than
/// the interval for a mean.
pub fn max_ci(values: &[f64], settings: BootstrapSettings) -> Result<BootstrapInterval, String> {
    percentile_ci(values, maximum, settings)
}

/// Bootstrap the fraction of observations satisfying a binary event.
pub fn fraction_ci(
    events: &[bool],
    settings: BootstrapSettings,
) -> Result<BootstrapInterval, String> {
    let values: Vec<f64> = events
        .iter()
        .map(|event| if *event { 1.0 } else { 0.0 })
        .collect();
    mean_ci(&values, settings)
}

fn validate(values: &[f64], settings: BootstrapSettings) -> Result<(), String> {
    if values.is_empty() {
        return Err("bootstrap needs at least one observation".into());
    }
    if values.iter().any(|value| !value.is_finite()) {
        return Err("bootstrap observations must be finite".into());
    }
    if settings.resamples < 100 {
        return Err("bootstrap requires at least 100 resamples".into());
    }
    if !(settings.confidence.is_finite() && 0.0 < settings.confidence && settings.confidence < 1.0)
    {
        return Err("bootstrap confidence must lie strictly between zero and one".into());
    }
    Ok(())
}

fn next_index(state: &mut u64, length: usize) -> usize {
    // xorshift64*: deterministic, local, and sufficient for a reproducible
    // confidence interval (not intended for cryptographic randomness).
    *state ^= *state >> 12;
    *state ^= *state << 25;
    *state ^= *state >> 27;
    let mixed = (*state).wrapping_mul(2_685_821_657_736_338_717);
    (mixed % length as u64) as usize
}

fn quantile(sorted: &[f64], probability: f64) -> f64 {
    let position = probability.clamp(0.0, 1.0) * (sorted.len() - 1) as f64;
    let lower = position.floor() as usize;
    let upper = position.ceil() as usize;
    if lower == upper {
        sorted[lower]
    } else {
        sorted[lower] + (sorted[upper] - sorted[lower]) * (position - lower as f64)
    }
}

fn mean(values: &[f64]) -> f64 {
    values.iter().sum::<f64>() / values.len() as f64
}

fn median(values: &[f64]) -> f64 {
    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);
    let middle = sorted.len() / 2;
    if sorted.len().is_multiple_of(2) {
        (sorted[middle - 1] + sorted[middle]) / 2.0
    } else {
        sorted[middle]
    }
}

fn maximum(values: &[f64]) -> f64 {
    values.iter().copied().fold(f64::NEG_INFINITY, f64::max)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pair_mean(pairs: &[(f64, f64)]) -> f64 {
        pairs.iter().map(|(x, y)| x + y).sum::<f64>() / (2.0 * pairs.len() as f64)
    }

    #[test]
    fn paired_bootstrap_resamples_pairs_together() {
        let pairs = [(1.0, 2.0), (2.0, 4.0), (3.0, 6.0), (4.0, 8.0)];
        let interval = paired_percentile_ci(
            &pairs,
            pair_mean,
            BootstrapSettings {
                resamples: 500,
                ..Default::default()
            },
        )
        .unwrap();
        assert!((interval.estimate - 3.75).abs() < 1e-12);
        assert!(interval.lower <= interval.estimate && interval.estimate <= interval.upper);
        // Same seed, same interval.
        let again = paired_percentile_ci(
            &pairs,
            pair_mean,
            BootstrapSettings {
                resamples: 500,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(interval, again);
    }

    #[test]
    fn paired_bootstrap_rejects_bad_input() {
        let settings = BootstrapSettings {
            resamples: 100,
            ..Default::default()
        };
        assert!(paired_percentile_ci(&[(1.0, 2.0)], pair_mean, settings).is_err());
        assert!(
            paired_percentile_ci(
                &[(1.0, f64::NAN), (2.0, 3.0), (3.0, 4.0)],
                pair_mean,
                settings
            )
            .is_err()
        );
    }

    #[test]
    fn constant_observations_have_exact_interval() {
        let interval = mean_ci(
            &[3.0, 3.0, 3.0, 3.0],
            BootstrapSettings {
                resamples: 100,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(
            interval,
            BootstrapInterval {
                estimate: 3.0,
                lower: 3.0,
                upper: 3.0
            }
        );
    }

    #[test]
    fn seed_makes_intervals_reproducible() {
        let values = [0.0, 1.0, 2.0, 3.0, 4.0];
        let settings = BootstrapSettings {
            resamples: 200,
            ..Default::default()
        };
        assert_eq!(
            mean_ci(&values, settings).unwrap(),
            mean_ci(&values, settings).unwrap()
        );
    }

    #[test]
    fn fraction_and_maximum_are_available() {
        let settings = BootstrapSettings {
            resamples: 100,
            ..Default::default()
        };
        let fraction = fraction_ci(&[true, false, true, true], settings).unwrap();
        assert!((fraction.estimate - 0.75).abs() < 1e-12);
        let maximum = max_ci(&[2.0, 4.0, 3.0], settings).unwrap();
        assert_eq!(maximum.estimate, 4.0);
    }

    #[test]
    fn invalid_inputs_are_rejected() {
        assert!(mean_ci(&[], BootstrapSettings::default()).is_err());
        assert!(mean_ci(&[f64::NAN], BootstrapSettings::default()).is_err());
        assert!(
            mean_ci(
                &[1.0],
                BootstrapSettings {
                    resamples: 99,
                    ..Default::default()
                }
            )
            .is_err()
        );
    }
}
