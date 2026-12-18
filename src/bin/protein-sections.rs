//! Profile ordered Cα backbone traces through the paper tube rasterizer.
//!
//! Geometry only: the reported observables are section topology `K(h)` and
//! section area. No DNA twist, no energetics, no biological claim.

use shtdna::io::{ProteinSelection, protein_chains, read_protein_file};
use shtdna::sht::backbone::{BackboneSettings, backbone_profile, ca_trace, section_backbone};
use shtdna::sht::geometry::{RESIDUAL_SMOOTHING_WINDOW, RESIDUAL_WINDOW_LEN, residual_windows};
use shtdna::sht::thread::{audit_orbits, audit_threads, orbit_threads, thread_phases};
use std::fs;

fn main() {
    if let Err(error) = run(std::env::args().skip(1).collect()) {
        eprintln!("error: {error}");
        std::process::exit(2);
    }
}

fn run(args: Vec<String>) -> Result<(), String> {
    let path = args.first().ok_or_else(usage)?.clone();
    let contents = fs::read_to_string(&path).map_err(|error| format!("{path}: {error}"))?;
    let chains = resolve_chains(&args, &contents, &path)?;
    if chains.len() != 1 && chains.len() != 2 {
        return Err("--chains must name one or two label chains".into());
    }
    let settings = BackboneSettings {
        slices: option(&args, "--slices")?
            .map(|value| {
                value
                    .parse::<usize>()
                    .map_err(|_| "--slices needs an integer")
            })
            .transpose()?
            .unwrap_or(64),
        tube_radius: option(&args, "--tube-radius")?
            .map(|value| {
                value
                    .parse::<f64>()
                    .map_err(|_| "--tube-radius needs a number")
            })
            .transpose()?
            .unwrap_or(1.0),
        cell_size: option(&args, "--cell-size")?
            .map(|value| {
                value
                    .parse::<f64>()
                    .map_err(|_| "--cell-size needs a number")
            })
            .transpose()?
            .unwrap_or(0.5),
        ..Default::default()
    };
    let structure = read_protein_file(
        &contents,
        &path,
        &ProteinSelection {
            chain_ids: chains.clone(),
            entity_ids: Vec::new(),
        },
    )?;
    let mut traces = Vec::with_capacity(chains.len());
    for chain in &chains {
        traces.push(ca_trace(&structure.atoms, chain)?);
    }
    let profile = backbone_profile(&traces, &settings)?;
    println!("height_angstrom,k,area_angstrom2");
    for section in &profile.sections {
        println!(
            "{:.6},{}, {:.6}",
            section.height, section.components, section.area
        );
    }
    eprintln!(
        "entry={} chains={} traces={} slices={} max_k={} interior_max_k={} interior_multipass_fraction={:.6}",
        structure.entry_id,
        chains.join("+"),
        traces.len(),
        profile.sections.len(),
        profile.max_k,
        profile.interior_max_k,
        profile.interior_multipass_fraction,
    );
    if let Some(threads_path) = option(&args, "--threads-csv")? {
        // Two-density convergence audit: coarse sampling aliases fast phase
        // rotation into confidently wrong ramps, so helical_class is promoted
        // only on cross-density agreement (see sht::thread).
        let worked = section_backbone(&traces, &settings)?;
        let coarse = thread_phases(&worked.sections, &worked.graph)?;
        let mut fine_settings = settings;
        fine_settings.slices *= 2;
        let fine_worked = section_backbone(&traces, &fine_settings)?;
        let fine = thread_phases(&fine_worked.sections, &fine_worked.graph)?;
        let audited = audit_threads(&coarse, &fine);
        let coarse_orbits = orbit_threads(&worked.graph)?;
        let fine_orbits = orbit_threads(&fine_worked.graph)?;
        let audited_orbits = audit_orbits(&coarse_orbits, &fine_orbits);
        let mut csv = String::from(
            "thread_id,nodes,span_slices,slope_turns_per_angstrom,linearity_r2,helical_class,converged,slope_coarse,orbit_slope,orbit_r2,orbit_radius,orbit_class,orbit_converged\n",
        );
        for (index, thread) in audited.iter().enumerate() {
            let slope_coarse = if thread.slope_coarse.is_nan() {
                String::new()
            } else {
                format!("{:.6}", thread.slope_coarse)
            };
            let orbit = audited_orbits.get(index);
            let orbit_fields = match orbit {
                Some(orbit) => format!(
                    ",{:.6},{:.6},{:.6},{},{}",
                    orbit.thread.slope_turns_per_angstrom,
                    orbit.thread.linearity_r2,
                    orbit.thread.orbit_radius,
                    orbit.thread.helical_class,
                    orbit.converged,
                ),
                None => ",,,,,,".to_owned(),
            };
            csv.push_str(&format!(
                "{},{},{},{:.6},{:.6},{},{},{}{}\n",
                index,
                thread.thread.node_ids.len(),
                thread.thread.span_slices,
                thread.thread.slope_turns_per_angstrom,
                thread.thread.linearity_r2,
                thread.thread.helical_class,
                thread.converged,
                slope_coarse,
                orbit_fields,
            ));
        }
        fs::write(&threads_path, csv)
            .map_err(|error| format!("cannot write {threads_path}: {error}"))?;
        let helical = audited.iter().filter(|t| t.thread.helical_class).count();
        let converged = audited.iter().filter(|t| t.converged).count();
        let orbit_helical = audited_orbits
            .iter()
            .filter(|t| t.thread.helical_class)
            .count();
        eprintln!(
            "threads={} helical_class={} converged={} orbit_helical={} fine_slices={}",
            audited.len(),
            helical,
            converged,
            orbit_helical,
            fine_settings.slices,
        );
    }
    if let Some(residual_path) = option(&args, "--residual-csv")? {
        // Windowed residual twist per chain: hierarchy-aware local-helix
        // classification independent of the section/thread raster path.
        let mut csv = String::from(
            "entry,chain,window_start,window_end,slope_turns_per_residue,linearity_r2,helical_class\n",
        );
        for chain in &chains {
            let trace = ca_trace(&structure.atoms, chain)?;
            let windows = residual_windows(&trace, RESIDUAL_WINDOW_LEN, RESIDUAL_SMOOTHING_WINDOW)?;
            let helical = windows.iter().filter(|w| w.twist.helical_class).count();
            for window in &windows {
                csv.push_str(&format!(
                    "{},{},{},{},{:.6},{:.6},{}\n",
                    structure.entry_id,
                    chain,
                    window.start,
                    window.end,
                    window.twist.slope_turns_per_residue,
                    window.twist.linearity_r2,
                    window.twist.helical_class,
                ));
            }
            eprintln!(
                "residual entry={} chain={} windows={} helical={} fraction={:.4}",
                structure.entry_id,
                chain,
                windows.len(),
                helical,
                helical as f64 / windows.len() as f64,
            );
        }
        fs::write(&residual_path, csv)
            .map_err(|error| format!("cannot write {residual_path}: {error}"))?;
    }
    Ok(())
}

/// Resolve `--chains A[,B]` or `--chains auto`.
///
/// `auto` selects the file's only ATOM chain and fails closed on zero or
/// several chains, so batch runs over single-chain model files need no
/// per-file chain bookkeeping.
fn resolve_chains(args: &[String], contents: &str, path: &str) -> Result<Vec<String>, String> {
    let selection = option(args, "--chains")?;
    let auto = selection.as_deref() == Some("auto");
    if !auto {
        let chains = selection.ok_or_else(usage)?;
        return Ok(chains.split(',').map(str::to_owned).collect());
    }
    let chains = protein_chains(contents, path)?;
    if chains.len() != 1 {
        return Err(format!(
            "--chains auto needs exactly one ATOM chain, found {}",
            chains.len()
        ));
    }
    Ok(chains)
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
    "usage: protein-sections file.cif|file.pdb --chains A[,B]|auto [--slices N] [--tube-radius A] [--cell-size A] [--threads-csv path] [--residual-csv path]".into()
}
