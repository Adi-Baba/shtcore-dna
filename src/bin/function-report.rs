//! Label-gated nucleosome-positioning ablation report.
//!
//! This binary fits tiny, deterministic sequence-only logistic baselines on
//! an experimentally labeled cohort and evaluates them on a disjoint group
//! holdout plus an independent yeast cohort.  It deliberately refuses to
//! turn missing SHT/protein coordinates into features or biological claims.

use shtdna::sht::function::{
    BinaryPrediction, CalibratedLinearModel, LabeledExample, TargetKind,
    calibrated_linear_prediction, evaluate_binary, freeze_group_split, validate_group_disjoint,
};
use shtdna::sht::sequence::{NearestNeighborModel, ThermodynamicConditions};
use std::cmp::Ordering;
use std::fs;
use std::path::{Path, PathBuf};

#[derive(Clone, Debug)]
struct Row {
    source: String,
    id: String,
    group_id: String,
    label: bool,
    features: [f64; 2],
}

#[derive(Clone, Copy, Debug)]
struct Fit {
    intercept: f64,
    coefficients: [f64; 2],
}

fn main() {
    if let Err(error) = run() {
        eprintln!("error: {error}");
        std::process::exit(2);
    }
}

fn usage() -> String {
    "usage: function-report --cohort path.csv [--output path.csv]".into()
}

fn run() -> Result<(), String> {
    let raw: Vec<String> = std::env::args().skip(1).collect();
    if raw.iter().any(|arg| arg == "--help" || arg == "-h") {
        return Err(usage());
    }
    let cohort = argument(&raw, "--cohort")?
        .map(PathBuf::from)
        .ok_or_else(|| "--cohort is required".to_owned())?;
    let output = argument(&raw, "--output")?
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("results/function-nucleosome-ablation.csv"));
    let rows = read_rows(&cohort)?;
    let mut sources: Vec<String> = rows.iter().map(|row| row.source.clone()).collect();
    sources.sort();
    sources.dedup();
    if sources.len() < 2 {
        return Err("function report needs at least two source cohorts".into());
    }
    let train_source = sources
        .iter()
        .max_by_key(|source| rows.iter().filter(|row| &row.source == *source).count())
        .cloned()
        .ok_or_else(|| "function report has no training source".to_owned())?;
    let external_source = sources
        .iter()
        .find(|source| **source != train_source)
        .cloned()
        .ok_or_else(|| "function report has no external source".to_owned())?;
    let train_rows: Vec<Row> = rows
        .iter()
        .filter(|row| row.source == train_source)
        .cloned()
        .collect();
    let external_rows: Vec<Row> = rows
        .iter()
        .filter(|row| row.source == external_source)
        .cloned()
        .collect();
    let examples: Vec<LabeledExample> = train_rows
        .iter()
        .map(|row| LabeledExample {
            id: row.id.clone(),
            group_id: row.group_id.clone(),
            target: TargetKind::NucleosomePositioning,
            label: row.label,
            features: row.features.to_vec(),
        })
        .collect();
    let split = freeze_group_split(&examples)?;
    validate_group_disjoint(&examples, &split, |example| &example.group_id)?;
    let train_indices = split.train.clone();
    let test_indices = split.test.clone();
    if train_indices.is_empty() || test_indices.is_empty() {
        return Err("function report split produced empty train/test".into());
    }
    let mut report = String::from(
        "model,cohort,train_source,evaluated_source,count,brier_score,accuracy_at_half,expected_calibration_error,interval_coverage,bootstrap_brier_low,bootstrap_brier_high,bootstrap_accuracy_low,bootstrap_accuracy_high,status,note\n",
    );
    for (model_name, feature_indices) in [
        ("sequence_gc_only", vec![0usize]),
        ("sequence_nn_energy_only", vec![1usize]),
        ("sequence_gc_plus_nn", vec![0usize, 1usize]),
    ] {
        let fit = fit_logistic(&train_rows, &train_indices, &feature_indices)?;
        for (cohort_name, cohort_rows, indices) in [
            ("group_holdout", &train_rows, test_indices.clone()),
            (
                "external_replication",
                &external_rows,
                (0..external_rows.len()).collect(),
            ),
        ] {
            let predictions = predict(&fit, cohort_rows, &indices, &feature_indices)?;
            let evaluation = evaluate_binary(&predictions, 10)?;
            let (brier_low, brier_high, accuracy_low, accuracy_high) =
                bootstrap(&predictions, 512, 20261118);
            report.push_str(&format!(
                "{model_name},{cohort_name},{},{},{:.8},{:.8},{:.8},{:.8},{:.8},{:.8},{:.8},{:.8},{:.8},ok,sequence-only baseline; no SHT/protein feature claim\n",
                csv_field(&train_source),
                csv_field(if cohort_name == "group_holdout" {
                    &train_source
                } else {
                    &external_source
                }),
                evaluation.count,
                evaluation.brier_score,
                evaluation.accuracy_at_half,
                evaluation.expected_calibration_error,
                evaluation.interval_coverage,
                brier_low,
                brier_high,
                accuracy_low,
                accuracy_high,
            ));
        }
    }
    for (model_name, note) in [
        (
            "sht_geometry",
            "not evaluable: cohort has sequences/labels but no C4' coordinates",
        ),
        (
            "protein_interface",
            "not evaluable: cohort has no protein coordinates or interface labels",
        ),
    ] {
        report.push_str(&format!(
            "{model_name},all,{train_source},all,0,,,,,,,,,not_evaluable,{}\n",
            csv_field(note)
        ));
    }
    if let Some(parent) = output.parent() {
        fs::create_dir_all(parent).map_err(|error| format!("cannot create report dir: {error}"))?;
    }
    fs::write(&output, report).map_err(|error| format!("cannot write report: {error}"))?;
    println!("train_source\t{train_source}");
    println!("external_source\t{external_source}");
    println!("report\t{}", output.display());
    Ok(())
}

fn argument(raw: &[String], name: &str) -> Result<Option<String>, String> {
    for (index, arg) in raw.iter().enumerate() {
        if let Some(value) = arg.strip_prefix(&format!("{name}=")) {
            return Ok(Some(value.to_owned()));
        }
        if arg == name {
            return raw
                .get(index + 1)
                .cloned()
                .map(Some)
                .ok_or_else(|| format!("missing value after {name}"));
        }
    }
    Ok(None)
}

fn csv_field(value: &str) -> String {
    if value
        .chars()
        .any(|character| matches!(character, ',' | '"' | '\n' | '\r'))
    {
        format!("\"{}\"", value.replace('"', "\"\""))
    } else {
        value.to_owned()
    }
}

fn read_rows(path: &Path) -> Result<Vec<Row>, String> {
    let contents =
        fs::read_to_string(path).map_err(|error| format!("cannot read cohort: {error}"))?;
    let model = NearestNeighborModel::default();
    let conditions = ThermodynamicConditions::default();
    let mut rows = Vec::new();
    for (line_number, line) in contents.lines().enumerate() {
        if line_number == 0 {
            continue;
        }
        let fields: Vec<&str> = line.split(',').collect();
        if fields.len() != 5 {
            return Err(format!(
                "cohort line {} needs five CSV fields",
                line_number + 1
            ));
        }
        let label = match fields[4] {
            "0" => false,
            "1" => true,
            _ => return Err(format!("cohort line {} label must be 0/1", line_number + 1)),
        };
        let estimate = model.estimate(fields[3], conditions)?;
        rows.push(Row {
            source: fields[0].to_owned(),
            id: fields[1].to_owned(),
            group_id: fields[2].to_owned(),
            label,
            features: [
                estimate.features.gc_fraction,
                estimate.free_energy_kcal_mol / 100.0,
            ],
        });
    }
    if rows.is_empty() {
        return Err("cohort has no rows".into());
    }
    Ok(rows)
}

fn fit_logistic(rows: &[Row], indices: &[usize], feature_indices: &[usize]) -> Result<Fit, String> {
    if feature_indices.is_empty() || feature_indices.len() > 2 {
        return Err("logistic feature block must contain one or two features".into());
    }
    let mut intercept = 0.0;
    let mut coefficients = [0.0; 2];
    let learning_rate = 0.15;
    let regularization = 0.05;
    for _ in 0..5000 {
        let mut grad_intercept = 0.0;
        let mut gradients = [0.0; 2];
        for index in indices {
            let row = rows
                .get(*index)
                .ok_or_else(|| format!("training index {index} out of bounds"))?;
            let mut logit = intercept;
            for (slot, feature_index) in feature_indices.iter().enumerate() {
                logit += coefficients[slot] * row.features[*feature_index];
            }
            let probability = sigmoid(logit);
            let residual = probability - if row.label { 1.0 } else { 0.0 };
            grad_intercept += residual;
            for (slot, feature_index) in feature_indices.iter().enumerate() {
                gradients[slot] += residual * row.features[*feature_index];
            }
        }
        let count = indices.len() as f64;
        intercept -= learning_rate * grad_intercept / count;
        for slot in 0..feature_indices.len() {
            coefficients[slot] -=
                learning_rate * (gradients[slot] / count + regularization * coefficients[slot]);
        }
    }
    Ok(Fit {
        intercept,
        coefficients,
    })
}

fn predict(
    fit: &Fit,
    rows: &[Row],
    indices: &[usize],
    feature_indices: &[usize],
) -> Result<Vec<BinaryPrediction>, String> {
    let model = CalibratedLinearModel {
        intercept: fit.intercept,
        coefficients: fit.coefficients[..feature_indices.len()].to_vec(),
        feature_blocks: feature_indices
            .iter()
            .map(|index| match index {
                0 => "sequence_gc".into(),
                1 => "sequence_nn_energy".into(),
                _ => "unknown".into(),
            })
            .collect(),
    };
    indices
        .iter()
        .map(|index| {
            let row = rows
                .get(*index)
                .ok_or_else(|| format!("prediction index {index} out of bounds"))?;
            let features: Vec<f64> = feature_indices
                .iter()
                .map(|feature_index| row.features[*feature_index])
                .collect();
            let probability = sigmoid(calibrated_linear_prediction(&model, &features)?);
            Ok(BinaryPrediction {
                probability,
                lower_probability: probability,
                upper_probability: probability,
                observed: row.label,
            })
        })
        .collect()
}

fn sigmoid(value: f64) -> f64 {
    if value >= 0.0 {
        1.0 / (1.0 + (-value).exp())
    } else {
        let exp = value.exp();
        exp / (1.0 + exp)
    }
}

fn bootstrap(
    predictions: &[BinaryPrediction],
    samples: usize,
    mut state: u64,
) -> (f64, f64, f64, f64) {
    let mut brier = Vec::with_capacity(samples);
    let mut accuracy = Vec::with_capacity(samples);
    for _ in 0..samples {
        let mut brier_sum = 0.0;
        let mut correct = 0usize;
        for _ in predictions {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            let index = (state as usize) % predictions.len();
            let prediction = predictions[index];
            let label = if prediction.observed { 1.0 } else { 0.0 };
            brier_sum += (prediction.probability - label).powi(2);
            if (prediction.probability >= 0.5) == prediction.observed {
                correct += 1;
            }
        }
        brier.push(brier_sum / predictions.len() as f64);
        accuracy.push(correct as f64 / predictions.len() as f64);
    }
    brier.sort_by(|left, right| left.partial_cmp(right).unwrap_or(Ordering::Equal));
    accuracy.sort_by(|left, right| left.partial_cmp(right).unwrap_or(Ordering::Equal));
    let low = samples / 40;
    let high = samples.saturating_sub(1 + samples / 40);
    (brier[low], brier[high], accuracy[low], accuracy[high])
}
