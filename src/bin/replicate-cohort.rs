//! Validate raw replicate energy rows with `sht::replicate` and emit the
//! aggregate benchmark format consumed by `sequence-sht`.
//!
//! This intentionally keeps intake narrow: the checked-in builder emits
//! comma-free scalar fields, and malformed rows fail closed rather than being
//! silently coerced.

use shtdna::sht::replicate::{ReplicateEnergy, aggregate_replicates};
use std::collections::BTreeMap;
use std::fs;
use std::path::PathBuf;

#[derive(Debug)]
struct Args {
    raw: PathBuf,
    benchmark: PathBuf,
    audit: PathBuf,
}

fn main() {
    if let Err(error) = run() {
        eprintln!("error: {error}");
        std::process::exit(2);
    }
}

fn run() -> Result<(), String> {
    let args = parse_args(std::env::args().skip(1).collect())?;
    let text = fs::read_to_string(&args.raw)
        .map_err(|error| format!("cannot read {}: {error}", args.raw.display()))?;
    let mut rows = Vec::new();
    let mut classes = BTreeMap::<String, String>::new();
    for (line_number, line) in text.lines().enumerate().skip(1) {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = line.split(',').collect();
        if fields.len() < 7 {
            return Err(format!(
                "raw replicate line {} needs at least seven fields",
                line_number + 1
            ));
        }
        let source = fields[0].to_owned();
        let sequence = fields[1].to_owned();
        let class = fields[6].to_owned();
        if let Some(previous) = classes.insert(sequence.clone(), class.clone())
            && previous != class
        {
            return Err(format!("sequence {sequence} mixes transition classes"));
        }
        rows.push(ReplicateEnergy {
            source,
            sequence,
            replicate_id: fields[2].to_owned(),
            free_energy_kcal_mol: parse_f64(fields[3], "free_energy", line_number + 1)?,
            temperature_k: parse_f64(fields[4], "temperature", line_number + 1)?,
            sodium_molar: parse_f64(fields[5], "sodium", line_number + 1)?,
        });
    }
    let aggregates = aggregate_replicates(&rows)?;
    let mut benchmark = String::from(
        "source,sequence,measured_minus_delta_g37_kcal_mol,measurement_sd_kcal_mol,temperature_k,sodium_molar,transition_class,source_id\n",
    );
    let mut audit = String::from(
        "source,sequence,replicate_count,mean_free_energy_kcal_mol,measurement_sd_kcal_mol,temperature_k,sodium_molar,transition_class\n",
    );
    for aggregate in &aggregates {
        let class = classes
            .get(&aggregate.sequence)
            .ok_or_else(|| format!("missing transition class for {}", aggregate.sequence))?;
        // sequence-sht's benchmark contract stores the positive −ΔG value;
        // the replicate API itself retains the physical (negative) ΔG.
        benchmark.push_str(&format!(
            "{},{},{:.12},{:.12},{:.12},{:.12},{},delta-melt:{}\n",
            aggregate.source,
            aggregate.sequence,
            -aggregate.mean_free_energy_kcal_mol,
            aggregate.measurement_sd_kcal_mol,
            aggregate.temperature_k,
            aggregate.sodium_molar,
            class,
            aggregate.sequence
        ));
        audit.push_str(&format!(
            "{},{},{},{:.12},{:.12},{:.12},{:.12},{}\n",
            aggregate.source,
            aggregate.sequence,
            aggregate.replicate_count,
            aggregate.mean_free_energy_kcal_mol,
            aggregate.measurement_sd_kcal_mol,
            aggregate.temperature_k,
            aggregate.sodium_molar,
            class
        ));
    }
    write_parented(&args.benchmark, &benchmark)?;
    write_parented(&args.audit, &audit)?;
    println!(
        "raw_rows={} aggregates={} benchmark={} audit={}",
        rows.len(),
        aggregates.len(),
        args.benchmark.display(),
        args.audit.display()
    );
    Ok(())
}

fn parse_args(raw: Vec<String>) -> Result<Args, String> {
    let value = |name: &str| -> Result<PathBuf, String> {
        let prefix = format!("{name}=");
        for (index, arg) in raw.iter().enumerate() {
            if let Some(value) = arg.strip_prefix(&prefix) {
                return Ok(PathBuf::from(value));
            }
            if arg == name {
                return raw
                    .get(index + 1)
                    .map(PathBuf::from)
                    .ok_or_else(|| format!("missing value after {name}"));
            }
        }
        Err(format!("missing required argument {name}"))
    };
    Ok(Args {
        raw: value("--raw")?,
        benchmark: value("--benchmark")?,
        audit: value("--audit")?,
    })
}

fn parse_f64(value: &str, field: &str, line: usize) -> Result<f64, String> {
    value
        .parse::<f64>()
        .map_err(|_| format!("bad {field} at raw replicate line {line}"))
}

fn write_parented(path: &PathBuf, contents: &str) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent)
            .map_err(|error| format!("cannot create {}: {error}", parent.display()))?;
    }
    fs::write(path, contents).map_err(|error| format!("cannot write {}: {error}", path.display()))
}
