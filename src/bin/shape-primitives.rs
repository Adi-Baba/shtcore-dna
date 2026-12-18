//! Batch runner for the pre-registered incremental-validity study.
//!
//! Frozen design: `docs/incremental-validity-study.md`. It reads every
//! `.cif` in a directory, applies automatic exactly-two-DNA-chain
//! selection, labels each file by `_entity_poly.type`, and writes the
//! frozen C4′ centerline primitives. No manual chain selection, no tuning
//! arguments, no model fitting here.
//!
//! Usage:
//! `shape-primitives <structures-dir> [--out PATH] [--threads N]`

use shtdna::io::{mmcif::declares_polypeptide, read_structure};
use shtdna::sht::primitives::{
    CenterlinePrimitives, PRIMITIVE_SMOOTHING_WINDOW, analyze_primitives,
};
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

fn usage() -> String {
    "usage: shape-primitives <structures-dir> [--out PATH] [--threads N]".into()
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
    let mut output = PathBuf::from("results/incremental-validity/shape-primitives.csv");
    let mut threads = std::thread::available_parallelism()
        .map(|value| value.get())
        .unwrap_or(1)
        .min(8);
    let mut index = 1;
    while index < args.len() {
        match args[index].as_str() {
            "--out" => {
                output = PathBuf::from(args.get(index + 1).ok_or("--out requires a path")?);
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
    if let Some(parent) = output.parent() {
        fs::create_dir_all(parent)
            .map_err(|error| format!("cannot create {}: {error}", parent.display()))?;
    }

    eprintln!(
        "shape-primitives: {} files, {} threads, output {}",
        files.len(),
        threads,
        output.display()
    );
    let next = AtomicUsize::new(0);
    let done = AtomicUsize::new(0);
    let rows = std::thread::scope(|scope| {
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
                        if completed.is_multiple_of(500) {
                            eprintln!("shape-primitives: {completed}/{}", files.len());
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

    let mut rows = rows;
    rows.sort_by(|left, right| left.entry_id.cmp(&right.entry_id));
    write_rows(&output, &rows)?;
    let ok = rows.iter().filter(|row| row.status == "ok").count();
    eprintln!(
        "shape-primitives: wrote {} rows ({} ok) to {}",
        rows.len(),
        ok,
        output.display()
    );
    Ok(())
}

struct Row {
    entry_id: String,
    status: &'static str,
    skip_reason: String,
    protein_complexed: bool,
    primitives: Option<CenterlinePrimitives>,
}

fn process_file(path: &Path) -> Row {
    let entry_id = path
        .file_stem()
        .and_then(|stem| stem.to_str())
        .unwrap_or("UNKNOWN")
        .to_ascii_uppercase();
    let contents = match fs::read_to_string(path) {
        Ok(contents) => contents,
        Err(error) => {
            return Row::skip(entry_id, format!("read_error: {error}"), false);
        }
    };
    let protein_complexed = match declares_polypeptide(&contents) {
        Ok(value) => value,
        Err(error) => {
            return Row::skip(entry_id, format!("entity_poly_error: {error}"), false);
        }
    };
    let path_hint = path.display().to_string();
    let duplex = match read_structure(&contents, &path_hint, None) {
        Ok(duplex) => duplex,
        Err(error) => {
            return Row::skip(
                entry_id,
                format!("structure_error: {error}"),
                protein_complexed,
            );
        }
    };
    let mut strands = [Vec::new(), Vec::new()];
    for nucleotide in &duplex.nucleotides {
        if nucleotide.strand_index < 2 {
            strands[nucleotide.strand_index].push(nucleotide.coordinate);
        }
    }
    match analyze_primitives(&strands, PRIMITIVE_SMOOTHING_WINDOW) {
        Ok(primitives) => Row {
            entry_id,
            status: "ok",
            skip_reason: String::new(),
            protein_complexed,
            primitives: Some(primitives),
        },
        Err(error) => Row::skip(
            entry_id,
            format!("primitive_error: {error}"),
            protein_complexed,
        ),
    }
}

impl Row {
    fn skip(entry_id: String, reason: String, protein_complexed: bool) -> Self {
        Self {
            entry_id,
            status: "skip",
            skip_reason: reason,
            protein_complexed,
            primitives: None,
        }
    }
}

fn write_rows(path: &Path, rows: &[Row]) -> Result<(), String> {
    let mut out = String::from(
        "entry_id,status,skip_reason,protein_complexed,paired_residues,mean_curvature,max_curvature,median_curvature,curvature_sd,prominence,torsion_abs_mean,bend_direction_coherence\n",
    );
    for row in rows {
        let p = row.primitives;
        out.push_str(&format!(
            "{},{},{},{},{},{},{},{},{},{},{},{}\n",
            escape(&row.entry_id),
            row.status,
            escape(&row.skip_reason),
            row.protein_complexed,
            p.map(|value| value.points).unwrap_or(0),
            number(p.map(|value| value.mean_curvature)),
            number(p.map(|value| value.max_curvature)),
            number(p.map(|value| value.median_curvature)),
            number(p.map(|value| value.curvature_sd)),
            number(p.map(|value| value.prominence)),
            number(p.map(|value| value.torsion_abs_mean)),
            number(p.map(|value| value.bend_direction_coherence)),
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
    fn csv_escaping_handles_commas_and_quotes() {
        assert_eq!(escape("plain"), "plain");
        assert_eq!(escape("a,b"), "\"a,b\"");
        assert_eq!(escape("a\"b"), "\"a\"\"b\"");
    }
}
