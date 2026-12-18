//! Per-residue scoring of windowed residual-twist calls against DSSP labels.
//!
//! Labels are external (PDBe secondary-structure ranges); the classifier
//! under test is the windowed residual twist. A residue is called helical
//! when at least half of its covering windows classify helical. Residues
//! with no label range count as coil for specificity but are excluded from
//! sensitivity; residues absent from the trace are unmapped and reported
//! through coverage, never silently filled in.
use crate::io::dssp::{SsClass, SsRange};
use crate::sht::backbone::CaResidue;

/// Reference class of one scored residue.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DsspRef {
    Helix,
    Strand,
    Coil,
}

/// Per-residue join of a DSSP label and residual-window votes.
#[derive(Clone, Debug)]
pub struct ResidueScore {
    pub residue_id: i64,
    pub insertion_code: Option<String>,
    pub dssp: DsspRef,
    pub windows: usize,
    pub helical_windows: usize,
    pub call: bool,
}

/// Chain-level benchmark summary.
#[derive(Clone, Debug)]
pub struct ChainScore {
    pub residues: usize,
    pub mapped: usize,
    pub helix: usize,
    pub strand: usize,
    pub coil: usize,
    pub true_positives: usize,
    pub false_negatives: usize,
    pub true_negatives_strand: usize,
    pub false_positives_strand: usize,
    pub true_negatives_coil: usize,
    pub false_positives_coil: usize,
    pub window_helical_fraction: f64,
}

fn in_author_range(
    start: i64,
    start_insertion: &Option<String>,
    end: i64,
    end_insertion: &Option<String>,
    residue_id: i64,
    insertion_code: &Option<String>,
) -> bool {
    let start_ok = residue_id > start || (residue_id == start && insertion_code == start_insertion);
    let end_ok = residue_id < end || (residue_id == end && insertion_code == end_insertion);
    start_ok && end_ok
}

fn matches(range: &SsRange, residue: &CaResidue) -> bool {
    in_author_range(
        range.start,
        &range.start_insertion,
        range.end,
        &range.end_insertion,
        residue.residue_id,
        &residue.insertion_code,
    )
}

/// Score one chain: join trace residues to label ranges, vote windows.
///
/// `chain` must equal the range `chain_id` or `struct_asym_id`. Overlapping
/// helix/strand ranges on one residue fail closed. Window helical fraction
/// below uses every window once, like the panel CSVs.
pub fn score_chain(
    chain: &str,
    residues: &[CaResidue],
    windows: &[super::geometry::ResidualWindow],
    ranges: &[SsRange],
) -> Result<(Vec<ResidueScore>, ChainScore), String> {
    let relevant: Vec<&SsRange> = ranges
        .iter()
        .filter(|range| range.chain_id == chain || range.struct_asym_id == chain)
        .collect();
    if relevant.is_empty() {
        return Err(format!("no DSSP ranges match chain {chain}"));
    }
    let mut scores = Vec::with_capacity(residues.len());
    for (index, residue) in residues.iter().enumerate() {
        let mut class = DsspRef::Coil;
        let mut hits = 0;
        for range in &relevant {
            if matches(range, residue) {
                hits += 1;
                class = match range.class {
                    SsClass::Helix => DsspRef::Helix,
                    SsClass::Strand => DsspRef::Strand,
                };
            }
        }
        if hits > 1 {
            return Err(format!(
                "overlapping DSSP ranges on {}:{}",
                chain, residue.residue_id
            ));
        }
        let covering: Vec<&super::geometry::ResidualWindow> = windows
            .iter()
            .filter(|window| window.start <= index && index < window.end)
            .collect();
        let helical = covering
            .iter()
            .filter(|window| window.twist.helical_class)
            .count();
        scores.push(ResidueScore {
            residue_id: residue.residue_id,
            insertion_code: residue.insertion_code.clone(),
            dssp: class,
            windows: covering.len(),
            helical_windows: helical,
            call: !covering.is_empty() && helical * 2 >= covering.len(),
        });
    }
    let mut summary = ChainScore {
        residues: residues.len(),
        mapped: residues.len(),
        helix: 0,
        strand: 0,
        coil: 0,
        true_positives: 0,
        false_negatives: 0,
        true_negatives_strand: 0,
        false_positives_strand: 0,
        true_negatives_coil: 0,
        false_positives_coil: 0,
        window_helical_fraction: if windows.is_empty() {
            0.0
        } else {
            windows
                .iter()
                .filter(|window| window.twist.helical_class)
                .count() as f64
                / windows.len() as f64
        },
    };
    for score in &scores {
        match score.dssp {
            DsspRef::Helix => {
                summary.helix += 1;
                if score.call {
                    summary.true_positives += 1;
                } else {
                    summary.false_negatives += 1;
                }
            }
            DsspRef::Strand => {
                summary.strand += 1;
                if score.call {
                    summary.false_positives_strand += 1;
                } else {
                    summary.true_negatives_strand += 1;
                }
            }
            DsspRef::Coil => {
                summary.coil += 1;
                if score.call {
                    summary.false_positives_coil += 1;
                } else {
                    summary.true_negatives_coil += 1;
                }
            }
        }
    }
    Ok((scores, summary))
}

/// Detection of one DSSP helix range by residual calls.
///
/// A helix counts as detected when at least half of its trace residues are
/// called helical — the same majority rule as the per-residue call, applied
/// at the helix level so short helices are judged on their own span.
#[derive(Clone, Debug)]
pub struct HelixScore {
    pub chain: String,
    pub start: i64,
    pub end: i64,
    pub length: usize,
    pub residues_in_trace: usize,
    pub called: usize,
    pub detected: bool,
}

/// Score every DSSP helix range on the scored residues.
///
/// Only ranges of `SsClass::Helix` on the selected chains are considered.
/// Ranges with no trace residues are reported undetected with zero
/// coverage rather than dropped.
pub fn score_helices(chain: &str, scores: &[ResidueScore], ranges: &[SsRange]) -> Vec<HelixScore> {
    let mut out = Vec::new();
    for range in ranges.iter().filter(|range| {
        range.class == SsClass::Helix && (range.chain_id == chain || range.struct_asym_id == chain)
    }) {
        let mut in_trace = 0;
        let mut called = 0;
        for score in scores {
            if in_author_range(
                range.start,
                &range.start_insertion,
                range.end,
                &range.end_insertion,
                score.residue_id,
                &score.insertion_code,
            ) {
                in_trace += 1;
                if score.call {
                    called += 1;
                }
            }
        }
        out.push(HelixScore {
            chain: chain.to_owned(),
            start: range.start,
            end: range.end,
            length: (range.end - range.start + 1).max(0) as usize,
            residues_in_trace: in_trace,
            called,
            detected: in_trace > 0 && called * 2 >= in_trace,
        });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::super::geometry::{
        AlphaHelixParams, BetaStrandParams, RESIDUAL_SMOOTHING_WINDOW, RESIDUAL_WINDOW_LEN,
        alpha_helix, beta_strand, residual_windows,
    };
    use super::*;

    fn helix_scores() -> (Vec<ResidueScore>, ChainScore) {
        let helix = alpha_helix(AlphaHelixParams::default()).unwrap();
        let residues: Vec<CaResidue> = helix
            .iter()
            .enumerate()
            .map(|(i, coordinate)| CaResidue {
                residue_id: i as i64 + 1,
                insertion_code: None,
                coordinate: *coordinate,
            })
            .collect();
        let windows =
            residual_windows(&helix, RESIDUAL_WINDOW_LEN, RESIDUAL_SMOOTHING_WINDOW).unwrap();
        let ranges = vec![SsRange {
            chain_id: "A".into(),
            struct_asym_id: "A".into(),
            start: 1,
            start_insertion: None,
            end: 37,
            end_insertion: None,
            class: SsClass::Helix,
        }];
        score_chain("A", &residues, &windows, &ranges).unwrap()
    }

    #[test]
    fn helix_labels_score_perfectly() {
        let (scores, summary) = helix_scores();
        assert_eq!(summary.helix, 37);
        assert_eq!(summary.true_positives, 37);
        assert_eq!(summary.false_negatives, 0);
        assert!(scores.iter().all(|score| score.call));
        assert!((summary.window_helical_fraction - 1.0).abs() < 1e-12);
    }

    #[test]
    fn strand_labels_reject_every_window() {
        let strand = beta_strand(BetaStrandParams::default()).unwrap();
        let residues: Vec<CaResidue> = strand
            .iter()
            .enumerate()
            .map(|(i, coordinate)| CaResidue {
                residue_id: i as i64 + 1,
                insertion_code: None,
                coordinate: *coordinate,
            })
            .collect();
        let windows =
            residual_windows(&strand, RESIDUAL_WINDOW_LEN, RESIDUAL_SMOOTHING_WINDOW).unwrap();
        let ranges = vec![SsRange {
            chain_id: "A".into(),
            struct_asym_id: "A".into(),
            start: 1,
            start_insertion: None,
            end: 25,
            end_insertion: None,
            class: SsClass::Strand,
        }];
        let (scores, summary) = score_chain("A", &residues, &windows, &ranges).unwrap();
        assert_eq!(summary.strand, 25);
        assert_eq!(summary.false_positives_strand, 0);
        assert!(scores.iter().all(|score| !score.call));
    }

    #[test]
    fn helix_detection_follows_residue_calls() {
        let (scores, _) = helix_scores();
        let ranges = vec![SsRange {
            chain_id: "A".into(),
            struct_asym_id: "A".into(),
            start: 1,
            start_insertion: None,
            end: 37,
            end_insertion: None,
            class: SsClass::Helix,
        }];
        let helices = score_helices("A", &scores, &ranges);
        assert_eq!(helices.len(), 1);
        assert_eq!(helices[0].length, 37);
        assert_eq!(helices[0].residues_in_trace, 37);
        assert!(helices[0].detected);
        let short = vec![SsRange {
            chain_id: "A".into(),
            struct_asym_id: "A".into(),
            start: 100,
            start_insertion: None,
            end: 110,
            end_insertion: None,
            class: SsClass::Helix,
        }];
        let missing = score_helices("A", &scores, &short);
        assert_eq!(missing.len(), 1);
        assert_eq!(missing[0].residues_in_trace, 0);
        assert!(!missing[0].detected);
    }

    #[test]
    fn chain_mismatch_and_range_overlap_fail_closed() {
        let helix = alpha_helix(AlphaHelixParams::default()).unwrap();
        let residues: Vec<CaResidue> = helix
            .iter()
            .enumerate()
            .map(|(i, coordinate)| CaResidue {
                residue_id: i as i64 + 1,
                insertion_code: None,
                coordinate: *coordinate,
            })
            .collect();
        let windows =
            residual_windows(&helix, RESIDUAL_WINDOW_LEN, RESIDUAL_SMOOTHING_WINDOW).unwrap();
        let ranges = vec![SsRange {
            chain_id: "A".into(),
            struct_asym_id: "A".into(),
            start: 1,
            start_insertion: None,
            end: 37,
            end_insertion: None,
            class: SsClass::Helix,
        }];
        assert!(score_chain("Z", &residues, &windows, &ranges).is_err());
        let mut overlapping = ranges.clone();
        overlapping.push(SsRange {
            chain_id: "A".into(),
            struct_asym_id: "A".into(),
            start: 10,
            start_insertion: None,
            end: 20,
            end_insertion: None,
            class: SsClass::Strand,
        });
        assert!(score_chain("A", &residues, &windows, &overlapping).is_err());
    }
}
