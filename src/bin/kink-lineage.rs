//! Batch runner for the pre-registered kink–lineage study.
//!
//! Frozen design: `docs/kink-lineage-study.md`. The runner deliberately
//! has no manual chain selection and no tuning arguments. It reads every
//! `.cif` in a directory, applies automatic exactly-two-DNA-chain
//! selection, labels each file by `_entity_poly.type`, computes the frozen
//! kink metric and the frozen tube-section lineage, and writes one row per
//! structure plus one row per interior merge/split event.
//!
//! Usage:
//! `kink-lineage <structures-dir> [--out-prefix PATH] [--threads N]`
//!
//! Statistics are computed separately by
//! `scripts/kink_lineage_analysis.py`; this binary only measures.

use shtdna::io::{mmcif::declares_polypeptide, read_structure};
use shtdna::sht::helical::{HelicalSettings, analyze_helical};
use shtdna::sht::kink::{
    DEFAULT_SMOOTHING_WINDOW, KinkMetrics, analyze_kink, nearest_section_residue, paired_centerline,
};
use shtdna::sht::lineage::ComponentEventKind;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

/// Frozen event–kink proximity in residues.
const NEAR_RESIDUES: i64 = 3;

fn usage() -> String {
    "usage: kink-lineage <structures-dir> [--out-prefix PATH] [--threads N]".into()
}

fn main() {
    if let Err(error) = run() {
        eprintln!("error: {error}");
        std::process::exit(2);
    }
}

fn run() -> Result<(), String> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.iter().any(|arg| arg == "--help" || arg == "-h") {
        println!("{}", usage());
        return Ok(());
    }
    let directory = args.first().ok_or_else(usage).map(PathBuf::from)?;
    let mut out_prefix = PathBuf::from("results/kink-lineage/cohort");
    let mut threads = std::thread::available_parallelism()
        .map(|value| value.get())
        .unwrap_or(1)
        .min(8);
    let mut index = 1;
    while index < args.len() {
        match args[index].as_str() {
            "--out-prefix" => {
                out_prefix =
                    PathBuf::from(args.get(index + 1).ok_or("--out-prefix requires a path")?);
                index += 2;
            }
            "--threads" => {
                threads = args
                    .get(index + 1)
                    .ok_or("--threads requires an integer")?
                    .parse::<usize>()
                    .map_err(|_| "--threads must be a positive integer".to_string())?;
                if threads == 0 {
                    return Err("--threads must be at least one".into());
                }
                index += 2;
            }
            other => return Err(format!("unknown argument {other:?}\n{}", usage())),
        }
    }

    let mut files: Vec<PathBuf> = fs::read_dir(&directory)
        .map_err(|error| format!("cannot read {}: {error}", directory.display()))?
        .filter_map(|entry| entry.ok().map(|entry| entry.path()))
        .filter(|path| {
            path.extension()
                .and_then(|extension| extension.to_str())
                .is_some_and(|extension| extension.eq_ignore_ascii_case("cif"))
        })
        .collect();
    files.sort();
    if files.is_empty() {
        return Err(format!("no .cif files in {}", directory.display()));
    }

    if let Some(parent) = out_prefix.parent() {
        fs::create_dir_all(parent)
            .map_err(|error| format!("cannot create {}: {error}", parent.display()))?;
    }

    eprintln!(
        "kink-lineage: {} files, {} threads, prefix {}",
        files.len(),
        threads,
        out_prefix.display()
    );
    let next = AtomicUsize::new(0);
    let done = AtomicUsize::new(0);
    let results = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..threads)
            .map(|_| {
                let next = &next;
                let done = &done;
                let files = &files;
                scope.spawn(move || {
                    let mut out = Vec::new();
                    loop {
                        let index = next.fetch_add(1, Ordering::Relaxed);
                        let Some(path) = files.get(index) else {
                            break;
                        };
                        out.push(process_file(path));
                        let completed = done.fetch_add(1, Ordering::Relaxed) + 1;
                        if completed.is_multiple_of(250) {
                            eprintln!("kink-lineage: {completed}/{}", files.len());
                        }
                    }
                    out
                })
            })
            .collect();
        handles
            .into_iter()
            .flat_map(|handle| handle.join().expect("worker thread panicked"))
            .collect::<Vec<_>>()
    });

    let mut structure_rows: Vec<StructureRow> = Vec::with_capacity(results.len());
    let mut event_rows: Vec<EventRow> = Vec::new();
    for (structure, events) in results {
        structure_rows.push(structure);
        event_rows.extend(events);
    }
    structure_rows.sort_by(|left, right| left.entry_id.cmp(&right.entry_id));
    event_rows.sort_by(|left, right| {
        left.entry_id
            .cmp(&right.entry_id)
            .then(left.node_id.cmp(&right.node_id))
    });

    let structures_path = with_suffix(&out_prefix, "-structures.csv");
    let events_path = with_suffix(&out_prefix, "-events.csv");
    write_structures(&structures_path, &structure_rows)?;
    write_events(&events_path, &event_rows)?;

    let ok = structure_rows
        .iter()
        .filter(|row| row.status == "ok")
        .count();
    let kinked = structure_rows
        .iter()
        .filter(|row| row.status == "ok" && row.kink.is_some_and(|kink| kink.kink_present))
        .count();
    eprintln!(
        "kink-lineage: wrote {} structures ({} ok, {} kink-present) and {} events",
        structure_rows.len(),
        ok,
        kinked,
        event_rows.len()
    );
    eprintln!("kink-lineage: structures {}", structures_path.display());
    eprintln!("kink-lineage: events {}", events_path.display());
    Ok(())
}

fn with_suffix(prefix: &Path, suffix: &str) -> PathBuf {
    let mut name = prefix
        .file_name()
        .map(|name| name.to_os_string())
        .unwrap_or_else(|| "cohort".into());
    name.push(suffix);
    prefix.with_file_name(name)
}

struct StructureRow {
    entry_id: String,
    status: &'static str,
    skip_reason: String,
    protein_complexed: bool,
    chains: String,
    paired_residues: usize,
    valid_slices: usize,
    interior_start: usize,
    interior_end: usize,
    interior_residues: usize,
    kink: Option<KinkMetrics>,
    merge_split_events: usize,
    near_kink_events: usize,
    axis: [f64; 3],
}

impl StructureRow {
    fn skip(entry_id: String, reason: String, protein_complexed: bool) -> Self {
        Self {
            entry_id,
            status: "skip",
            skip_reason: reason,
            protein_complexed,
            chains: String::new(),
            paired_residues: 0,
            valid_slices: 0,
            interior_start: 0,
            interior_end: 0,
            interior_residues: 0,
            kink: None,
            merge_split_events: 0,
            near_kink_events: 0,
            axis: [f64::NAN; 3],
        }
    }
}

struct EventRow {
    entry_id: String,
    protein_complexed: bool,
    node_id: usize,
    event_kind: &'static str,
    slice_index: usize,
    height: f64,
    event_residue: usize,
    kink_residue: usize,
    distance_residues: i64,
    near_kink: bool,
}

fn process_file(path: &Path) -> (StructureRow, Vec<EventRow>) {
    let entry_id = path
        .file_stem()
        .and_then(|stem| stem.to_str())
        .unwrap_or("UNKNOWN")
        .to_ascii_uppercase();
    let contents = match fs::read_to_string(path) {
        Ok(contents) => contents,
        Err(error) => {
            return (
                StructureRow::skip(entry_id, format!("read_error: {error}"), false),
                Vec::new(),
            );
        }
    };
    let protein_complexed = match declares_polypeptide(&contents) {
        Ok(value) => value,
        Err(error) => {
            return (
                StructureRow::skip(entry_id, format!("entity_poly_error: {error}"), false),
                Vec::new(),
            );
        }
    };
    let path_hint = path.display().to_string();
    let duplex = match read_structure(&contents, &path_hint, None) {
        Ok(duplex) => duplex,
        Err(error) => {
            return (
                StructureRow::skip(
                    entry_id,
                    format!("structure_error: {error}"),
                    protein_complexed,
                ),
                Vec::new(),
            );
        }
    };
    let mut strands = [Vec::new(), Vec::new()];
    for nucleotide in &duplex.nucleotides {
        if nucleotide.strand_index < 2 {
            strands[nucleotide.strand_index].push(nucleotide.coordinate);
        }
    }
    let centerline = match paired_centerline(&strands) {
        Ok(centerline) => centerline,
        Err(error) => {
            return (
                StructureRow::skip(
                    entry_id,
                    format!("centerline_error: {error}"),
                    protein_complexed,
                ),
                Vec::new(),
            );
        }
    };
    let kink = match analyze_kink(&strands, DEFAULT_SMOOTHING_WINDOW) {
        Ok(kink) => kink,
        Err(error) => {
            return (
                StructureRow::skip(entry_id, format!("kink_error: {error}"), protein_complexed),
                Vec::new(),
            );
        }
    };
    let settings = HelicalSettings::default();
    let profile = match analyze_helical(&duplex, &settings) {
        Ok(profile) => profile,
        Err(error) => {
            return (
                StructureRow::skip(entry_id, format!("sht_error: {error}"), protein_complexed),
                Vec::new(),
            );
        }
    };

    let (slice_lo, slice_hi) = interior_bounds(profile.slices.len());
    let (residue_lo, residue_hi) = interior_bounds(kink.points);
    let interior_residues = residue_hi.saturating_sub(residue_lo) + 1;

    let mut events = Vec::new();
    for event in &profile.lineage.events {
        if !matches!(
            event.kind,
            ComponentEventKind::Merge | ComponentEventKind::Split
        ) {
            continue;
        }
        let Some(node) = profile.lineage.node(event.node) else {
            continue;
        };
        if node.slice_index < slice_lo || node.slice_index > slice_hi {
            continue;
        }
        let Some(event_residue) = nearest_section_residue(
            &centerline,
            profile.axis,
            profile.transverse_frame,
            node.height,
            node.centroid,
        ) else {
            continue;
        };
        let distance_residues = (event_residue as i64 - kink.kink_residue as i64).abs();
        events.push(EventRow {
            entry_id: entry_id.clone(),
            protein_complexed,
            node_id: event.node,
            event_kind: match event.kind {
                ComponentEventKind::Merge => "merge",
                ComponentEventKind::Split => "split",
                _ => "other",
            },
            slice_index: node.slice_index,
            height: node.height,
            event_residue,
            kink_residue: kink.kink_residue,
            distance_residues,
            near_kink: distance_residues <= NEAR_RESIDUES,
        });
    }
    let near_kink_events = events.iter().filter(|event| event.near_kink).count();
    let merge_split_events = events.len();

    (
        StructureRow {
            entry_id,
            status: "ok",
            skip_reason: String::new(),
            protein_complexed,
            chains: format!("{}:{}", duplex.chain_ids[0], duplex.chain_ids[1]),
            paired_residues: kink.points,
            valid_slices: profile.slices.len(),
            interior_start: slice_lo,
            interior_end: slice_hi,
            interior_residues,
            kink: Some(kink),
            merge_split_events,
            near_kink_events,
            axis: profile.axis,
        },
        events,
    )
}

fn interior_bounds(len: usize) -> (usize, usize) {
    if len == 0 {
        return (0, 0);
    }
    let last = len - 1;
    let low = (0.10 * last as f64).floor() as usize;
    let high = (0.90 * last as f64).ceil() as usize;
    (low.min(last), high.min(last))
}

fn write_structures(path: &Path, rows: &[StructureRow]) -> Result<(), String> {
    let mut out = String::from(
        "entry_id,status,skip_reason,protein_complexed,chains,paired_residues,valid_slices,interior_start,interior_end,interior_residues,kink_points,mean_curvature,max_curvature,median_curvature,prominence,kink_present,kink_residue,merge_split_events,near_kink_events,axis_x,axis_y,axis_z\n",
    );
    for row in rows {
        let kink = row.kink;
        out.push_str(&format!(
            "{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{}\n",
            escape(&row.entry_id),
            row.status,
            escape(&row.skip_reason),
            row.protein_complexed,
            escape(&row.chains),
            row.paired_residues,
            row.valid_slices,
            row.interior_start,
            row.interior_end,
            row.interior_residues,
            kink.map(|value| value.points).unwrap_or(0),
            number(kink.map(|value| value.mean_curvature)),
            number(kink.map(|value| value.max_curvature)),
            number(kink.map(|value| value.median_curvature)),
            number(kink.map(|value| value.prominence)),
            kink.map(|value| value.kink_present).unwrap_or(false),
            kink.map(|value| value.kink_residue).unwrap_or(0),
            row.merge_split_events,
            row.near_kink_events,
            number(Some(row.axis[0])),
            number(Some(row.axis[1])),
            number(Some(row.axis[2])),
        ));
    }
    fs::write(path, out).map_err(|error| format!("cannot write {}: {error}", path.display()))
}

fn write_events(path: &Path, rows: &[EventRow]) -> Result<(), String> {
    let mut out = String::from(
        "entry_id,protein_complexed,node_id,event_kind,slice_index,height_angstrom,event_residue,kink_residue,distance_residues,near_kink\n",
    );
    for row in rows {
        out.push_str(&format!(
            "{},{},{},{},{},{:.9},{},{},{},{}\n",
            escape(&row.entry_id),
            row.protein_complexed,
            row.node_id,
            row.event_kind,
            row.slice_index,
            row.height,
            row.event_residue,
            row.kink_residue,
            row.distance_residues,
            row.near_kink,
        ));
    }
    fs::write(path, out).map_err(|error| format!("cannot write {}: {error}", path.display()))
}

fn number(value: Option<f64>) -> String {
    match value {
        Some(value) if value.is_finite() => format!("{value:.9}"),
        _ => "NaN".into(),
    }
}

fn escape(value: &str) -> String {
    if value.contains([',', '"', '\n', '\r']) {
        format!("\"{}\"", value.replace('"', "\"\""))
    } else {
        value.to_owned()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interior_bounds_cover_the_frozen_ten_to_ninety_percent_window() {
        assert_eq!(interior_bounds(0), (0, 0));
        assert_eq!(interior_bounds(1), (0, 0));
        assert_eq!(interior_bounds(11), (1, 9));
        assert_eq!(interior_bounds(101), (10, 90));
    }

    #[test]
    fn csv_escaping_handles_commas_and_quotes() {
        assert_eq!(escape("plain"), "plain");
        assert_eq!(escape("a,b"), "\"a,b\"");
        assert_eq!(escape("a\"b"), "\"a\"\"b\"");
    }
}
