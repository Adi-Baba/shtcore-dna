//! Score sequences with the published intrinsic-curvature baseline.
//!
//! Input is a CSV with a header containing `construct_id` and `sequence`.
//! This command never consumes coordinates; it is the sequence-side control
//! for the SHT benchmark and fails on malformed/ambiguous bases.

use shtdna::sht::plectoneme::{CurvatureSettings, intrinsic_curvature};
use std::fs;
use std::path::PathBuf;

fn main() {
    if let Err(error) = run() {
        eprintln!("error: {error}");
        std::process::exit(2);
    }
}

fn run() -> Result<(), String> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let input = PathBuf::from(value(&args, "--input")?.ok_or(usage())?);
    let output =
        PathBuf::from(value(&args, "--output")?.unwrap_or_else(|| "curvature-profile.csv".into()));
    let parameter_sd_fraction = value(&args, "--parameter-sd-fraction")?
        .unwrap_or_else(|| "0".into())
        .parse::<f64>()
        .map_err(|_| "--parameter-sd-fraction must be finite".to_owned())?;
    let binding_handle_bp = value(&args, "--binding-handle-bp")?
        .unwrap_or_else(|| CurvatureSettings::default().binding_handle_bp.to_string())
        .parse::<usize>()
        .map_err(|_| "--binding-handle-bp must be an integer".to_owned())?;
    let average_plectoneme_length_bp = value(&args, "--average-plectoneme-length-bp")?
        .unwrap_or_else(|| {
            CurvatureSettings::default()
                .average_plectoneme_length_bp
                .to_string()
        })
        .parse::<usize>()
        .map_err(|_| "--average-plectoneme-length-bp must be an integer".to_owned())?;
    let settings = CurvatureSettings {
        parameter_sd_fraction,
        apply_end_effects: has_flag(&args, "--apply-end-effects"),
        binding_handle_bp,
        average_plectoneme_length_bp,
        ..Default::default()
    };
    let text = fs::read_to_string(&input)
        .map_err(|error| format!("cannot read {}: {error}", input.display()))?;
    let rows = parse_input(&text)?;
    if rows.is_empty() {
        return Err("input contains no construct rows".into());
    }
    let mut out = String::from(
        "construct_id,position_bp,window_min_bp,window_max_bp,curvature_angle_rad,curvature_sd_rad,propensity,propensity_sd,phase_rad,parameter_source,uncertainty_status\n",
    );
    for (construct_id, sequence) in rows {
        let profile = intrinsic_curvature(&sequence, settings)
            .map_err(|error| format!("construct {construct_id:?}: {error}"))?;
        for point in profile.points {
            out.push_str(&format!(
                "{},{},{},{},{:.12},{:.12},{:.12},{:.12},{:.12},{},{}\n",
                csv(&construct_id),
                point.position_bp,
                point.window_min_bp,
                point.window_max_bp,
                point.curvature_angle_rad,
                point.curvature_sd_rad,
                point.propensity,
                point.propensity_sd,
                point.phase_rad,
                csv(profile.parameter_source),
                profile.uncertainty_status,
            ));
        }
    }
    fs::write(&output, out)
        .map_err(|error| format!("cannot write {}: {error}", output.display()))?;
    println!("output\t{}", output.display());
    println!("parameter_source\teLife 7:e36557 Supplementary file 1");
    println!(
        "uncertainty\t{}",
        if parameter_sd_fraction > 0.0 {
            "relative_sensitivity_envelope"
        } else {
            "deterministic_published_parameters"
        }
    );
    Ok(())
}

fn usage() -> String {
    "usage: curvature-baseline --input constructs.csv [--output profile.csv] [--parameter-sd-fraction f] [--apply-end-effects --binding-handle-bp n --average-plectoneme-length-bp n]".into()
}

fn has_flag(args: &[String], name: &str) -> bool {
    args.iter().any(|arg| arg == name)
}

fn value(args: &[String], name: &str) -> Result<Option<String>, String> {
    let prefix = format!("{name}=");
    for (index, arg) in args.iter().enumerate() {
        if let Some(value) = arg.strip_prefix(&prefix) {
            return Ok(Some(value.to_owned()));
        }
        if arg == name {
            return args
                .get(index + 1)
                .map(|value| Some(value.clone()))
                .ok_or_else(|| format!("missing value after {name}"));
        }
    }
    Ok(None)
}

fn parse_input(text: &str) -> Result<Vec<(String, String)>, String> {
    let mut lines = text.lines().filter(|line| !line.trim().is_empty());
    let header = lines.next().ok_or("input is empty")?;
    let columns = header.split(',').map(str::trim).collect::<Vec<_>>();
    let id = columns
        .iter()
        .position(|column| *column == "construct_id")
        .ok_or("input header must contain construct_id")?;
    let sequence = columns
        .iter()
        .position(|column| *column == "sequence")
        .ok_or("input header must contain sequence")?;
    let mut rows = Vec::new();
    for (line_number, line) in lines.enumerate() {
        let fields = line.split(',').map(str::trim).collect::<Vec<_>>();
        if fields.len() != columns.len() {
            return Err(format!(
                "line {} has {} fields, expected {}",
                line_number + 2,
                fields.len(),
                columns.len()
            ));
        }
        if fields[id].is_empty() || fields[sequence].is_empty() {
            return Err(format!(
                "line {} has an empty construct_id or sequence",
                line_number + 2
            ));
        }
        rows.push((fields[id].to_owned(), fields[sequence].to_owned()));
    }
    Ok(rows)
}

fn csv(value: &str) -> String {
    if value.contains([',', '"', '\n']) {
        format!("\"{}\"", value.replace('"', "\"\""))
    } else {
        value.to_owned()
    }
}
