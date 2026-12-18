//! Contour-aware SHT section assignment and apex-window export.
//!
//! Unlike `sequence-sht`, this binary never assigns one residue to one
//! projected height. It exports every ordered residue segment crossing each
//! section and all conservative component candidates for that crossing.

use shtdna::io::read_structure;
use shtdna::sht::contour_slice_assignment::{
    ContourApexWindow, ContourAssignmentSettings, ContourSliceAssignment, apex_windows,
    assign_contour_slices,
};
use shtdna::sht::helical::{HelicalAxisChoice, HelicalSettings, analyze_helical};
use shtdna::sht::lineage::ComponentEventKind;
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
    "usage: contour-apex <file.cif|file.pdb> --chains A,B [--axis pca|raw-anisotropy] [--slices N] [--cell-size A] [--tube-radius A] [--min-k N] [--csv path] [--apex-csv path]".into()
}

fn run() -> Result<(), String> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let positional: Vec<&String> = args.iter().filter(|arg| !arg.starts_with("--")).collect();
    let path = positional.first().ok_or_else(usage)?;
    let flag = |name: &str| {
        args.iter()
            .position(|arg| arg == name)
            .and_then(|index| args.get(index + 1))
            .cloned()
            .or_else(|| {
                args.iter()
                    .find_map(|arg| arg.strip_prefix(&format!("{name}=")).map(str::to_owned))
            })
    };
    let chains = parse_chains(flag("--chains").ok_or_else(|| "--chains is required".to_owned())?)?;
    let axis = match flag("--axis").unwrap_or_else(|| "pca".into()).as_str() {
        "pca" => HelicalAxisChoice::Pca,
        "raw-anisotropy" => HelicalAxisChoice::RawAnisotropy,
        "centered-anisotropy" => HelicalAxisChoice::CenteredAnisotropy,
        other => {
            return Err(format!(
                "unknown --axis {other:?}; want pca|raw-anisotropy|centered-anisotropy"
            ));
        }
    };
    let slices = parse_usize(flag("--slices"), 32, "--slices")?;
    let min_k = parse_usize(flag("--min-k"), 3, "--min-k")?;
    if min_k == 0 {
        return Err("--min-k must be positive".into());
    }
    let cell_size = parse_f64(flag("--cell-size"), 0.50, "--cell-size")?;
    let tube_radius = parse_f64(flag("--tube-radius"), 1.0, "--tube-radius")?;
    let contents =
        fs::read_to_string(path).map_err(|error| format!("cannot read {path}: {error}"))?;
    let duplex = read_structure(&contents, path, Some(chains))?;
    let profile = analyze_helical(
        &duplex,
        &HelicalSettings {
            requested_slices: slices,
            axis,
            raster: RasterSettings {
                cell_size,
                tube_radius,
                ..Default::default()
            },
            ..Default::default()
        },
    )?;
    let assignments =
        assign_contour_slices(&duplex, &profile, ContourAssignmentSettings::default())?;
    let windows = apex_windows(&assignments, min_k)?;
    print_summary(&profile, &assignments, &windows, min_k);
    if let Some(path) = flag("--csv") {
        write_slice_csv(
            PathBuf::from(path),
            &profile.entry_id,
            &profile.axis_choice,
            &assignments,
        )?;
    }
    if let Some(path) = flag("--apex-csv") {
        write_apex_csv(PathBuf::from(path), &profile.entry_id, &windows)?;
    }
    Ok(())
}

fn parse_chains(value: String) -> Result<[String; 2], String> {
    let parts: Vec<&str> = value.split(',').collect();
    if parts.len() != 2 || parts.iter().any(|part| part.is_empty()) {
        return Err("--chains needs exactly two IDs like A,B".into());
    }
    Ok([parts[0].to_owned(), parts[1].to_owned()])
}

fn parse_usize(value: Option<String>, default: usize, name: &str) -> Result<usize, String> {
    value
        .map(|value| {
            value
                .parse()
                .map_err(|_| format!("{name} must be an unsigned integer"))
        })
        .unwrap_or(Ok(default))
}

fn parse_f64(value: Option<String>, default: f64, name: &str) -> Result<f64, String> {
    let parsed = value
        .map(|value| value.parse().map_err(|_| format!("{name} must be finite")))
        .unwrap_or(Ok(default))?;
    if !parsed.is_finite() || parsed <= 0.0 {
        return Err(format!("{name} must be finite and positive"));
    }
    Ok(parsed)
}

fn print_summary(
    profile: &shtdna::sht::helical::HelicalProfile,
    assignments: &[ContourSliceAssignment],
    windows: &[ContourApexWindow],
    min_k: usize,
) {
    let max_k = assignments.iter().map(|slice| slice.k).max().unwrap_or(0);
    let multipass = assignments.iter().filter(|slice| slice.k >= min_k).count();
    let births = count_events(assignments, ComponentEventKind::Birth);
    let deaths = count_events(assignments, ComponentEventKind::Death);
    let merges = count_events(assignments, ComponentEventKind::Merge);
    let splits = count_events(assignments, ComponentEventKind::Split);
    println!("model\tcontour_aware_paper_tube_sections");
    println!("entry_id\t{}", profile.entry_id);
    println!("chains\t{}:{}", profile.chain_ids[0], profile.chain_ids[1]);
    println!("axis_choice\t{:?}", profile.axis_choice);
    println!(
        "axis\t[{:.6}, {:.6}, {:.6}]",
        profile.axis[0], profile.axis[1], profile.axis[2]
    );
    println!("cell_size_A\t{:.6}", profile.cell_size);
    println!("slices\t{}", assignments.len());
    println!("max_k\t{}", max_k);
    println!(
        "multipass_fraction_k_ge_{}\t{:.6}",
        min_k,
        multipass as f64 / assignments.len() as f64
    );
    println!("twist_turns\t{:.9}", profile.twist_turns);
    println!(
        "axis_winding_proxy_turns\t{:.9}",
        profile.axis_winding_turns
    );
    println!("lineage_birth_events\t{}", births);
    println!("lineage_death_events\t{}", deaths);
    println!("lineage_merge_events\t{}", merges);
    println!("lineage_split_events\t{}", splits);
    println!(
        "contour_intersections\t{}",
        assignments
            .iter()
            .map(|slice| slice.intersections.len())
            .sum::<usize>()
    );
    println!(
        "component_hits\t{}",
        assignments
            .iter()
            .map(|slice| slice.component_hits.len())
            .sum::<usize>()
    );
    println!("apex_windows\t{}", windows.len());
    println!("differential_writhe_status\tnot_identifiable_no_matched_straight_control");
    for (index, window) in windows.iter().enumerate() {
        println!(
            "apex_window_{}\tslices={:?};max_k={};residue_windows={:?};events={:?};ambiguous_component_hits={}",
            index,
            window.slice_indices,
            window.max_k,
            window.residue_windows,
            window.event_kinds,
            window.ambiguous_component_hit_count
        );
    }
}

fn count_events(assignments: &[ContourSliceAssignment], kind: ComponentEventKind) -> usize {
    assignments
        .iter()
        .flat_map(|slice| slice.event_kinds.iter())
        .filter(|event| **event == kind)
        .count()
}

fn write_slice_csv(
    path: PathBuf,
    entry: &str,
    axis: &HelicalAxisChoice,
    assignments: &[ContourSliceAssignment],
) -> Result<(), String> {
    let mut out = String::from(
        "entry_id,axis_choice,slice_index,height_angstrom,k,intersection_count,component_hit_count,ambiguous_component_hit_count,event_kinds,contour_intervals\n",
    );
    for slice in assignments {
        let intervals = slice
            .intersections
            .iter()
            .map(|intersection| {
                format!(
                    "s{}:{}-{}@{:.6}",
                    intersection.strand_index,
                    intersection.start_residue_index,
                    intersection.end_residue_index,
                    intersection.fraction
                )
            })
            .collect::<Vec<_>>()
            .join(";");
        let ambiguous = slice
            .component_hits
            .iter()
            .filter(|hit| hit.candidate_count > 1)
            .count();
        let events = slice
            .event_kinds
            .iter()
            .map(|kind| event_name(*kind))
            .collect::<Vec<_>>()
            .join("|");
        out.push_str(&format!(
            "{entry},{axis:?},{},{:.9},{},{},{},{},{events},{intervals}\n",
            slice.slice_index,
            slice.height,
            slice.k,
            slice.intersections.len(),
            slice.component_hits.len(),
            ambiguous,
        ));
    }
    write_file(path, out)
}

fn write_apex_csv(path: PathBuf, entry: &str, windows: &[ContourApexWindow]) -> Result<(), String> {
    let mut out = String::from(
        "entry_id,window_index,max_k,slice_indices,strand_index,min_segment_index,max_segment_index,interval_count,component_hit_count,ambiguous_component_hit_count,event_kinds\n",
    );
    for (window_index, window) in windows.iter().enumerate() {
        let slices = window
            .slice_indices
            .iter()
            .map(usize::to_string)
            .collect::<Vec<_>>()
            .join("|");
        let events = window
            .event_kinds
            .iter()
            .map(|kind| event_name(*kind))
            .collect::<Vec<_>>()
            .join("|");
        if window.residue_windows.is_empty() {
            out.push_str(&format!(
                "{entry},{window_index},{},{slices},,,,,{}, {},{}\n",
                window.max_k,
                window.component_hit_count,
                window.ambiguous_component_hit_count,
                events
            ));
            continue;
        }
        for residue_window in &window.residue_windows {
            out.push_str(&format!(
                "{entry},{window_index},{},{},{},{},{},{},{},{},{}\n",
                window.max_k,
                slices,
                residue_window.strand_index,
                residue_window.min_segment_index,
                residue_window.max_segment_index,
                residue_window.interval_count,
                window.component_hit_count,
                window.ambiguous_component_hit_count,
                events
            ));
        }
    }
    write_file(path, out)
}

fn event_name(kind: ComponentEventKind) -> &'static str {
    match kind {
        ComponentEventKind::Isolated => "isolated",
        ComponentEventKind::Birth => "birth",
        ComponentEventKind::Death => "death",
        ComponentEventKind::Continuation => "continuation",
        ComponentEventKind::Split => "split",
        ComponentEventKind::Merge => "merge",
        ComponentEventKind::Ambiguous => "ambiguous",
    }
}

fn write_file(path: PathBuf, contents: String) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent).map_err(|error| error.to_string())?;
    }
    fs::write(path, contents).map_err(|error| error.to_string())
}
