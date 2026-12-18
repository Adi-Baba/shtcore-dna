//! Label-gated biological-function prediction scaffolding.
//!
//! Geometry and sequence features are inputs only. This module freezes
//! group-disjoint splits and evaluates externally supplied predictions; it
//! intentionally does not train a biological model or infer function from an
//! unlabeled structure.

use std::collections::BTreeMap;

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum TargetKind {
    NucleosomePositioning,
    ProteinBinding,
    Accessibility,
    Custom(String),
}

#[derive(Clone, Debug)]
pub struct LabeledExample {
    pub id: String,
    pub group_id: String,
    pub target: TargetKind,
    pub label: bool,
    pub features: Vec<f64>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FrozenSplit {
    pub train: Vec<usize>,
    pub validation: Vec<usize>,
    pub test: Vec<usize>,
    pub scheme: String,
}

/// Freeze a deterministic group-disjoint 8/1/1 split. Group IDs are sorted
/// lexicographically before assignment, so sequence/protein replicates cannot
/// leak across partitions and reordering the input rows does not change the
/// partition membership.
pub fn freeze_group_split(examples: &[LabeledExample]) -> Result<FrozenSplit, String> {
    if examples.len() < 3 {
        return Err("function split needs at least three examples".into());
    }
    if examples
        .iter()
        .flat_map(|example| example.features.iter())
        .any(|value| !value.is_finite())
    {
        return Err("function features must be finite".into());
    }
    let mut groups: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
    for (index, example) in examples.iter().enumerate() {
        groups.entry(&example.group_id).or_default().push(index);
    }
    if groups.len() < 3 {
        return Err("function split needs at least three groups".into());
    }
    let mut split = FrozenSplit {
        train: Vec::new(),
        validation: Vec::new(),
        test: Vec::new(),
        scheme: "sorted_group_index_mod_10: train=0..7, validation=8, test=9".into(),
    };
    for (group_index, indices) in groups.into_values().enumerate() {
        match group_index % 10 {
            8 => split.validation.extend(indices),
            9 => split.test.extend(indices),
            _ => split.train.extend(indices),
        }
    }
    if split.validation.is_empty() || split.test.is_empty() {
        return Err("group split needs at least one validation and test group".into());
    }
    Ok(split)
}

/// Verify a frozen split for one leakage axis. Callers can run this once with
/// a protein-group key and once with a sequence-group key before evaluating a
/// binding model; no group is allowed to straddle train/validation/test.
pub fn validate_group_disjoint(
    examples: &[LabeledExample],
    split: &FrozenSplit,
    group_key: fn(&LabeledExample) -> &str,
) -> Result<(), String> {
    let partitions = [
        (&split.train, "train"),
        (&split.validation, "validation"),
        (&split.test, "test"),
    ];
    let mut owner = BTreeMap::<String, &str>::new();
    for (indices, partition) in partitions {
        for index in indices {
            let example = examples
                .get(*index)
                .ok_or_else(|| format!("{partition} index {index} is out of bounds"))?;
            let group = group_key(example).to_owned();
            if let Some(previous) = owner.insert(group.clone(), partition)
                && previous != partition
            {
                return Err(format!(
                    "group {group} straddles {previous} and {partition}"
                ));
            }
        }
    }
    Ok(())
}

#[derive(Clone, Debug)]
pub struct CalibratedLinearModel {
    pub intercept: f64,
    pub coefficients: Vec<f64>,
    pub feature_blocks: Vec<String>,
}

/// Apply a caller-fitted, explicitly named linear calibration model. The
/// function does not fit coefficients and therefore cannot create a hidden
/// biological claim from geometry alone.
pub fn calibrated_linear_prediction(
    model: &CalibratedLinearModel,
    features: &[f64],
) -> Result<f64, String> {
    if model.coefficients.len() != features.len()
        || model.coefficients.iter().any(|value| !value.is_finite())
        || !model.intercept.is_finite()
        || features.iter().any(|value| !value.is_finite())
    {
        return Err("calibrated model and feature dimensions/values do not match".into());
    }
    Ok(model.intercept
        + model
            .coefficients
            .iter()
            .zip(features)
            .map(|(coefficient, feature)| coefficient * feature)
            .sum::<f64>())
}

#[derive(Clone, Copy, Debug)]
pub struct BinaryPrediction {
    pub probability: f64,
    pub lower_probability: f64,
    pub upper_probability: f64,
    pub observed: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub struct CalibrationBin {
    pub lower_probability: f64,
    pub upper_probability: f64,
    pub count: usize,
    pub mean_probability: f64,
    pub observed_fraction: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct BinaryEvaluation {
    pub count: usize,
    pub brier_score: f64,
    pub accuracy_at_half: f64,
    pub expected_calibration_error: f64,
    pub interval_coverage: f64,
    pub calibration_bins: Vec<CalibrationBin>,
}

/// Evaluate externally supplied probabilistic predictions. No prediction is
/// generated here, making the absence of labeled data impossible to hide.
pub fn evaluate_binary(
    predictions: &[BinaryPrediction],
    bin_count: usize,
) -> Result<BinaryEvaluation, String> {
    if predictions.is_empty() || bin_count == 0 {
        return Err("binary evaluation needs predictions and bins".into());
    }
    if predictions.iter().any(|prediction| {
        !prediction.probability.is_finite()
            || !prediction.lower_probability.is_finite()
            || !prediction.upper_probability.is_finite()
            || !(0.0..=1.0).contains(&prediction.probability)
            || !(0.0..=1.0).contains(&prediction.lower_probability)
            || !(0.0..=1.0).contains(&prediction.upper_probability)
            || prediction.lower_probability > prediction.upper_probability
    }) {
        return Err("binary probabilities must be finite and in [0,1]".into());
    }
    let mut bins = Vec::new();
    let mut ece = 0.0;
    for bin in 0..bin_count {
        let lower = bin as f64 / bin_count as f64;
        let upper = (bin + 1) as f64 / bin_count as f64;
        let members: Vec<&BinaryPrediction> = predictions
            .iter()
            .filter(|prediction| {
                prediction.probability >= lower
                    && (prediction.probability < upper
                        || (bin + 1 == bin_count && prediction.probability <= upper))
            })
            .collect();
        if members.is_empty() {
            continue;
        }
        let mean_probability = members
            .iter()
            .map(|prediction| prediction.probability)
            .sum::<f64>()
            / members.len() as f64;
        let observed_fraction = members
            .iter()
            .filter(|prediction| prediction.observed)
            .count() as f64
            / members.len() as f64;
        ece += members.len() as f64 / predictions.len() as f64
            * (mean_probability - observed_fraction).abs();
        bins.push(CalibrationBin {
            lower_probability: lower,
            upper_probability: upper,
            count: members.len(),
            mean_probability,
            observed_fraction,
        });
    }
    let brier_score = predictions
        .iter()
        .map(|prediction| {
            let label = if prediction.observed { 1.0 } else { 0.0 };
            (prediction.probability - label).powi(2)
        })
        .sum::<f64>()
        / predictions.len() as f64;
    let accuracy_at_half = predictions
        .iter()
        .filter(|prediction| (prediction.probability >= 0.5) == prediction.observed)
        .count() as f64
        / predictions.len() as f64;
    let interval_coverage = predictions
        .iter()
        .filter(|prediction| {
            (prediction.observed && prediction.upper_probability >= 0.5)
                || (!prediction.observed && prediction.lower_probability <= 0.5)
        })
        .count() as f64
        / predictions.len() as f64;
    Ok(BinaryEvaluation {
        count: predictions.len(),
        brier_score,
        accuracy_at_half,
        expected_calibration_error: ece,
        interval_coverage,
        calibration_bins: bins,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn examples() -> Vec<LabeledExample> {
        (0..30)
            .map(|index| LabeledExample {
                id: format!("e{index}"),
                group_id: format!("g{index}"),
                target: TargetKind::Accessibility,
                label: index % 2 == 0,
                features: vec![index as f64],
            })
            .collect()
    }

    #[test]
    fn split_is_group_disjoint_and_order_invariant() {
        let first = freeze_group_split(&examples()).unwrap();
        let mut reversed = examples();
        reversed.reverse();
        let second = freeze_group_split(&reversed).unwrap();
        let ids = |rows: &[LabeledExample], indices: &[usize]| {
            indices
                .iter()
                .map(|index| rows[*index].id.clone())
                .collect::<Vec<_>>()
        };
        assert_eq!(ids(&examples(), &first.test), ids(&reversed, &second.test));
        assert!(first.train.iter().all(|index| !first.test.contains(index)));
    }

    #[test]
    fn evaluation_reports_calibration_and_interval_coverage() {
        let report = evaluate_binary(
            &[
                BinaryPrediction {
                    probability: 0.9,
                    lower_probability: 0.0,
                    upper_probability: 0.4,
                    observed: true,
                },
                BinaryPrediction {
                    probability: 0.1,
                    lower_probability: 0.6,
                    upper_probability: 1.0,
                    observed: false,
                },
            ],
            5,
        )
        .unwrap();
        assert_eq!(report.count, 2);
        assert_eq!(report.accuracy_at_half, 1.0);
        assert_eq!(report.interval_coverage, 0.0);
        assert!(report.expected_calibration_error > 0.0);
    }

    #[test]
    fn group_disjoint_validation_and_explicit_calibration_are_checked() {
        let examples = examples();
        let split = freeze_group_split(&examples).unwrap();
        validate_group_disjoint(&examples, &split, |example| &example.group_id).unwrap();
        let model = CalibratedLinearModel {
            intercept: 1.0,
            coefficients: vec![2.0, -1.0],
            feature_blocks: vec!["sht".into(), "sequence".into()],
        };
        assert_eq!(
            calibrated_linear_prediction(&model, &[3.0, 2.0]).unwrap(),
            5.0
        );
    }
}
