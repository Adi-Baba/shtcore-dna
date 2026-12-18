/// End-to-end SHT duplex analysis on one mmCIF or PDB file.
/// Prints a summary; `--csv out.csv` also writes the per-slice profile.
use shtdna::io::read_structure;
use shtdna::sht::convergence::{ConvergenceSettings, analyze_with_convergence};
use shtdna::sht::export::{
    component_csv, lineage_edges_csv, lineage_events_csv, lineage_nodes_csv, slice_csv,
};
use shtdna::sht::helical::{HelicalAxisChoice, HelicalSettings, analyze_helical};
use shtdna::sht::tube::RasterSettings;
use std::fs;
use std::path::PathBuf;

fn main() {
    if let Err(error) = run() {
        eprintln!("error: {error}");
        std::process::exit(2);
    }
}

fn usage() -> String {
    "usage: analyze <file.cif|file.pdb> [--axis pca|raw-anisotropy] [--slices N] [--tube-radius A] [--cell-size A] [--check-convergence FACTOR] [--csv slices.csv] [--components-csv components.csv] [--lineage-nodes-csv nodes.csv] [--lineage-edges-csv edges.csv] [--lineage-events-csv events.csv] [--chains A,B]"
        .into()
}

fn run() -> Result<(), String> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let positional: Vec<&String> = args.iter().filter(|a| !a.starts_with("--")).collect();
    let path = positional.first().ok_or_else(usage)?;
    let flag = |name: &str| {
        args.iter()
            .position(|a| a == name)
            .and_then(|i| args.get(i + 1))
            .cloned()
            .or_else(|| {
                args.iter()
                    .find_map(|a| a.strip_prefix(&format!("{name}=")).map(str::to_owned))
            })
    };
    let axis_name = flag("--axis").unwrap_or_else(|| "pca".into());
    let slices = match flag("--slices") {
        None => 200,
        Some(value) => value
            .parse::<usize>()
            .map_err(|_| format!("expected unsigned integer for --slices: {value:?}"))?,
    };
    let chains = match flag("--chains") {
        None => None,
        Some(value) => {
            let parts: Vec<&str> = value.split(',').collect();
            if parts.len() != 2 {
                return Err("--chains needs exactly two IDs like A,B".into());
            }
            Some([parts[0].to_owned(), parts[1].to_owned()])
        }
    };
    let contents =
        fs::read_to_string(path).map_err(|error| format!("cannot read {path}: {error}"))?;
    let duplex = read_structure(&contents, path, chains)?;
    let axis = match axis_name.as_str() {
        "pca" => HelicalAxisChoice::Pca,
        "raw-anisotropy" => HelicalAxisChoice::RawAnisotropy,
        "centered-anisotropy" => HelicalAxisChoice::CenteredAnisotropy,
        other => {
            return Err(format!(
                "unknown paper --axis {other:?}; want pca|raw-anisotropy|centered-anisotropy"
            ));
        }
    };
    let tube_radius = match flag("--tube-radius") {
        None => 1.0,
        Some(value) => value
            .parse::<f64>()
            .map_err(|_| format!("expected number for --tube-radius: {value:?}"))?,
    };
    let cell_size = match flag("--cell-size") {
        None => 0.125,
        Some(value) => value
            .parse::<f64>()
            .map_err(|_| format!("expected number for --cell-size: {value:?}"))?,
    };
    let settings = HelicalSettings {
        requested_slices: slices,
        axis,
        raster: RasterSettings {
            tube_radius,
            cell_size,
            ..Default::default()
        },
        ..Default::default()
    };
    let convergence_factor = flag("--check-convergence")
        .map(|value| {
            value
                .parse::<f64>()
                .map_err(|_| format!("expected factor for --check-convergence: {value:?}"))
        })
        .transpose()?;
    let (profile, convergence) = if let Some(refinement_factor) = convergence_factor {
        let (profile, report) = analyze_with_convergence(
            &duplex,
            &settings,
            ConvergenceSettings {
                refinement_factor,
                ..Default::default()
            },
        )?;
        (profile, Some(report))
    } else {
        (analyze_helical(&duplex, &settings)?, None)
    };
    println!("model\tpaper_tube_sections");
    println!("entry_id\t{}", profile.entry_id);
    println!("chains\t{}:{}", profile.chain_ids[0], profile.chain_ids[1]);
    println!("axis_choice\t{:?}", profile.axis_choice);
    println!(
        "axis\t[{:.6}, {:.6}, {:.6}]",
        profile.axis[0], profile.axis[1], profile.axis[2]
    );
    println!("axial_length_A\t{:.4}", profile.axial_length);
    println!("valid_slices\t{}", profile.slices.len());
    println!("twist_turns\t{:.6}", profile.twist_turns);
    println!(
        "axis_winding_proxy_turns\t{:.6}",
        profile.axis_winding_turns
    );
    println!("relaxed_twist_turns\t{:.6}", profile.relaxed_twist_turns);
    println!(
        "sigma_axis_winding_proxy\t{:.6}",
        profile.sigma_axis_winding
    );
    println!("lineage_nodes\t{}", profile.lineage.nodes.len());
    println!("lineage_edges\t{}", profile.lineage.edges.len());
    if let Some(report) = &convergence {
        println!("convergence_refined_cell_A\t{:.6}", report.fine_cell_size);
        println!(
            "convergence_axis_drift_rad\t{:.6e}",
            report.axis_drift_radians
        );
        println!(
            "convergence_k_mismatches\t{}",
            report.component_count_disagreements.len()
        );
        println!(
            "convergence_max_relative_area\t{:.6e}",
            report.max_relative_area
        );
        println!(
            "convergence_max_centroid_A\t{:.6e}",
            report.max_centroid_distance
        );
        println!(
            "convergence_max_q_over_a_A2\t{:.6e}",
            report.max_normalized_moment_difference
        );
        println!(
            "convergence_twist_delta_turns\t{:.6e}",
            report.twist_turn_delta
        );
        println!(
            "convergence_axis_winding_delta_turns\t{:.6e}",
            report.axis_winding_turn_delta
        );
        println!("convergence_passes\t{}", report.passes);
    }
    eprintln!(
        "note: paper mode uses rasterized true tube-plane sections with raw moments; axis winding remains a projected proxy, not Gauss writhe."
    );
    write_optional_csv(flag("--csv"), slice_csv(&profile), "csv")?;
    write_optional_csv(
        flag("--components-csv"),
        component_csv(&profile),
        "components_csv",
    )?;
    write_optional_csv(
        flag("--lineage-nodes-csv"),
        lineage_nodes_csv(&profile),
        "lineage_nodes_csv",
    )?;
    write_optional_csv(
        flag("--lineage-edges-csv"),
        lineage_edges_csv(&profile),
        "lineage_edges_csv",
    )?;
    write_optional_csv(
        flag("--lineage-events-csv"),
        lineage_events_csv(&profile),
        "lineage_events_csv",
    )?;
    Ok(())
}

fn write_optional_csv(path: Option<String>, contents: String, label: &str) -> Result<(), String> {
    let Some(path) = path else {
        return Ok(());
    };
    let out_path = PathBuf::from(path);
    if let Some(parent) = out_path.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent).map_err(|e| e.to_string())?;
    }
    fs::write(&out_path, contents).map_err(|e| e.to_string())?;
    println!("{label}\t{}", out_path.display());
    Ok(())
}
