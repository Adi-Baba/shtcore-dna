//! Join per-model SHT residual fractions with TM-scores and test whether
//! SHT-space distance to native tracks model quality.
//!
//! Inputs are built separately: residual CSVs from `protein-sections
//! --residual-csv` (one per model plus `NATIVE.csv`) and a TM-score table
//! with `model,tm_score` rows from local TMalign runs. The verdict is a
//! bootstrapped Spearman interval per target and pooled, against the
//! predeclared direction (distance shrinks as TM-score grows).

use shtdna::sht::bootstrap::BootstrapSettings;
use shtdna_decoy::{spearman_ci, verdict};
use std::collections::BTreeMap;
use std::fs;

fn main() {
    if let Err(error) = run(std::env::args().skip(1).collect()) {
        eprintln!("error: {error}");
        std::process::exit(2);
    }
}

fn read_csv(path: &str) -> Result<Vec<Vec<String>>, String> {
    let text = fs::read_to_string(path).map_err(|error| format!("{path}: {error}"))?;
    let mut rows = Vec::new();
    for (index, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }
        if index == 0 {
            continue;
        }
        rows.push(line.split(',').map(str::to_owned).collect());
    }
    Ok(rows)
}

/// Mean helical fraction over a residual CSV's windows.
fn helical_fraction(path: &str) -> Result<(f64, usize), String> {
    let rows = read_csv(path)?;
    if rows.is_empty() {
        return Err(format!("no windows in {path}"));
    }
    let mut helical = 0;
    for row in &rows {
        let flag = row
            .get(6)
            .ok_or_else(|| format!("bad residual row in {path}"))?;
        if flag.trim() == "true" {
            helical += 1;
        }
    }
    Ok((helical as f64 / rows.len() as f64, rows.len()))
}

fn evaluate_pairs(target: &str, pairs: &[(f64, f64)], expect_negative: bool) -> Result<(), String> {
    if pairs.len() < 10 {
        return Err("need at least ten joined models".into());
    }
    let (distances, tms): (Vec<f64>, Vec<f64>) = pairs.iter().copied().unzip();
    let interval = spearman_ci(&distances, &tms, BootstrapSettings::default())?;
    eprintln!(
        "spearman target={target} n={} rho={:.4} ci=[{:.4},{:.4}] verdict={}",
        pairs.len(),
        interval.estimate,
        interval.lower,
        interval.upper,
        verdict(&interval, expect_negative),
    );
    Ok(())
}

fn run(args: Vec<String>) -> Result<(), String> {
    let pooled: Vec<String> = args
        .iter()
        .filter_map(|arg| arg.strip_prefix("--pool=").map(str::to_owned))
        .collect();
    if !pooled.is_empty() {
        let mut rows_out = Vec::new();
        let mut pairs = Vec::new();
        for path in &pooled {
            for row in read_csv(path)? {
                let name = row
                    .first()
                    .ok_or_else(|| format!("bad pooled row in {path}"))?
                    .clone();
                let tm: f64 = row
                    .get(1)
                    .ok_or_else(|| format!("bad pooled TM in {path}"))?
                    .trim()
                    .parse()
                    .map_err(|_| format!("bad pooled TM in {path}"))?;
                let fraction: f64 = row
                    .get(2)
                    .ok_or_else(|| format!("bad pooled fraction in {path}"))?
                    .trim()
                    .parse()
                    .map_err(|_| format!("bad pooled fraction in {path}"))?;
                let distance: f64 = row
                    .get(3)
                    .ok_or_else(|| format!("bad pooled distance in {path}"))?
                    .trim()
                    .parse()
                    .map_err(|_| format!("bad pooled distance in {path}"))?;
                if !tm.is_finite() || !fraction.is_finite() || !distance.is_finite() {
                    return Err(format!("non-finite pooled pair in {path}"));
                }
                rows_out.push((name, tm, fraction, distance));
                pairs.push((distance, tm));
            }
        }
        println!("model,tm_score,helical_fraction,sht_distance");
        for (name, tm, fraction, distance) in &rows_out {
            println!("{name},{tm},{fraction:.6},{distance:.6}");
        }
        return evaluate_pairs("POOLED", &pairs, true);
    }
    let scores_dir = option(&args, "--scores")?.ok_or_else(usage)?;
    let tm_path = option(&args, "--tm")?.ok_or_else(usage)?;
    let target = option(&args, "--target")?.ok_or_else(usage)?;
    let native_fraction = {
        let (fraction, _) = helical_fraction(&format!("{scores_dir}/NATIVE.csv"))?;
        fraction
    };
    let mut tm: BTreeMap<String, f64> = BTreeMap::new();
    for row in read_csv(&tm_path)? {
        let name = row
            .first()
            .ok_or_else(|| format!("bad TM row in {tm_path}"))?
            .clone();
        let value: f64 = row
            .get(1)
            .ok_or_else(|| format!("bad TM row in {tm_path}"))?
            .trim()
            .parse()
            .map_err(|_| format!("bad TM value in {tm_path}"))?;
        if !value.is_finite() {
            return Err(format!("non-finite TM score in {tm_path}"));
        }
        tm.insert(name, value);
    }
    println!("model,tm_score,helical_fraction,sht_distance");
    let mut distances = Vec::new();
    let mut tms = Vec::new();
    let mut missing = 0;
    let mut names: Vec<String> = tm.keys().cloned().collect();
    names.sort();
    for name in &names {
        let path = format!("{scores_dir}/{name}.csv");
        let fraction = match helical_fraction(&path) {
            Ok((fraction, _)) => fraction,
            Err(_) => {
                missing += 1;
                continue;
            }
        };
        let distance = (fraction - native_fraction).abs();
        println!("{name},{},{fraction:.6},{distance:.6}", tm[name]);
        distances.push(distance);
        tms.push(tm[name]);
    }
    eprintln!(
        "joined target={target} models={} missing={} native_fraction={:.4}",
        distances.len(),
        missing,
        native_fraction,
    );
    let pairs: Vec<(f64, f64)> = distances.into_iter().zip(tms).collect();
    evaluate_pairs(&target, &pairs, true)?;
    Ok(())
}

fn option(args: &[String], name: &str) -> Result<Option<String>, String> {
    if let Some(index) = args.iter().position(|arg| arg == name) {
        return args
            .get(index + 1)
            .cloned()
            .map(Some)
            .ok_or_else(|| format!("missing value after {name}"));
    }
    Ok(args
        .iter()
        .find_map(|arg| arg.strip_prefix(&format!("{name}=")).map(str::to_owned)))
}

fn usage() -> String {
    "usage: decoy-eval --scores dir --tm tm.csv --target T1024 | decoy-eval --pool a.csv --pool b.csv".into()
}
// MARKER_FROM_BASH_12345
