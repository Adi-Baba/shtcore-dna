//! Score windowed residual-twist calls against PDBe secondary-structure labels.
//!
//! Labels are external (DSSP-derived PDBe ranges); the classifier is fixed
//! on fixtures. Per-residue calls use majority vote of covering windows;
//! unlabeled residues count as coil, unmapped residues are excluded with
//! coverage reported. No biological claim is made by the scorer.
use shtdna::io::{ProteinSelection, protein_chains, read_pdbe_labels, read_protein_file};
use shtdna::sht::backbone::ca_residues;
use shtdna::sht::eval::{DsspRef, score_chain, score_helices};
use shtdna::sht::geometry::{RESIDUAL_SMOOTHING_WINDOW, RESIDUAL_WINDOW_LEN, residual_windows};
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
    if chains.is_empty() {
        return Err("--chains needs at least one label chain".into());
    }
    let labels_path = option(&args, "--labels")?.ok_or_else(usage)?;
    let window_len = option(&args, "--window")?
        .map(|value| {
            value
                .parse::<usize>()
                .map_err(|_| "--window needs an integer")
        })
        .transpose()?
        .unwrap_or(RESIDUAL_WINDOW_LEN);
    let smoothing = option(&args, "--smoothing")?
        .map(|value| {
            value
                .parse::<usize>()
                .map_err(|_| "--smoothing needs an integer")
        })
        .transpose()?
        .unwrap_or(RESIDUAL_SMOOTHING_WINDOW);
    let labels =
        fs::read_to_string(&labels_path).map_err(|error| format!("{labels_path}: {error}"))?;
    let ranges = read_pdbe_labels(&labels)?;
    let structure = read_protein_file(
        &contents,
        &path,
        &ProteinSelection {
            chain_ids: chains.clone(),
            entity_ids: Vec::new(),
        },
    )?;
    println!("entry,chain,residue_id,insertion,dssp,n_windows,n_helical,fraction,call");
    for chain in &chains {
        let residues = ca_residues(&structure.atoms, chain)?;
        let trace: Vec<shtdna::geom::vec3::V3> =
            residues.iter().map(|residue| residue.coordinate).collect();
        let windows = residual_windows(&trace, window_len, smoothing)?;
        let (scores, summary) = score_chain(chain, &residues, &windows, &ranges)?;
        for score in &scores {
            let dssp = match score.dssp {
                DsspRef::Helix => "H",
                DsspRef::Strand => "E",
                DsspRef::Coil => "C",
            };
            println!(
                "{},{},{},{},{},{},{},{:.4},{}",
                structure.entry_id,
                chain,
                score.residue_id,
                score.insertion_code.clone().unwrap_or_default(),
                dssp,
                score.windows,
                score.helical_windows,
                score.helical_windows as f64 / score.windows.max(1) as f64,
                score.call,
            );
        }
        let sensitivity = summary.true_positives as f64
            / (summary.true_positives + summary.false_negatives).max(1) as f64;
        let strand_total = summary.true_negatives_strand + summary.false_positives_strand;
        let coil_total = summary.true_negatives_coil + summary.false_positives_coil;
        eprintln!(
            "score entry={} chain={} residues={} H={} E={} C={} sensitivity={:.4} strand_fp={}/{} coil_fp={}/{} window_fraction={:.4}",
            structure.entry_id,
            chain,
            summary.residues,
            summary.helix,
            summary.strand,
            summary.coil,
            sensitivity,
            summary.false_positives_strand,
            strand_total,
            summary.false_positives_coil,
            coil_total,
            summary.window_helical_fraction,
        );
        if let Some(helix_path) = option(&args, "--helix-csv")? {
            let helices = score_helices(chain, &scores, &ranges);
            let mut csv = String::from(
                "entry,chain,helix_start,helix_end,length,residues_in_trace,called,detected\n",
            );
            for helix in &helices {
                csv.push_str(&format!(
                    "{},{},{},{},{},{},{},{}\n",
                    structure.entry_id,
                    helix.chain,
                    helix.start,
                    helix.end,
                    helix.length,
                    helix.residues_in_trace,
                    helix.called,
                    helix.detected,
                ));
            }
            fs::write(&helix_path, csv)
                .map_err(|error| format!("cannot write {helix_path}: {error}"))?;
            let detected = helices.iter().filter(|h| h.detected).count();
            eprintln!(
                "helices entry={} chain={} detected={}/{}",
                structure.entry_id,
                chain,
                detected,
                helices.len(),
            );
        }
    }
    Ok(())
}

/// Resolve `--chains A[,B]` or `--chains auto` (exactly one ATOM chain).
fn resolve_chains(args: &[String], contents: &str, path: &str) -> Result<Vec<String>, String> {
    let selection = option(args, "--chains")?;
    if selection.as_deref() != Some("auto") {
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
    "usage: dssp-score file.cif --chains A[,B]|auto --labels ss.json [--window N] [--smoothing N] [--helix-csv path]".into()
}
