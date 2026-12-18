//! Ambiguity-preserving contour-to-section assignments.
//!
//! A projected SHT height is not a one-to-one coordinate on a looped or
//! plectonemic strand.  This module therefore records every ordered residue
//! segment whose centerline crosses each retained SHT section.  Component
//! candidates are conservative moment-derived transverse matches; they are
//! never reduced to one nearest residue.  Sequence joins must treat a slice
//! with multiple intervals as ambiguous.

use crate::geom::vec3::dot;
use crate::io::{Duplex, Nucleotide};
use crate::sht::helical::HelicalProfile;
use crate::sht::lineage::ComponentEventKind;
use std::f64::consts::PI;

/// Numerical tolerances for contour-section assignment.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ContourAssignmentSettings {
    /// Tolerance for a section plane coincident with a projected segment end.
    pub height_tolerance: f64,
    /// Additional transverse allowance beyond the component's equal-area
    /// radius.  This intentionally errs toward retaining ambiguity.
    pub component_distance_tolerance: f64,
}

impl Default for ContourAssignmentSettings {
    fn default() -> Self {
        Self {
            height_tolerance: 1e-8,
            component_distance_tolerance: 1.0,
        }
    }
}

/// One ordered residue-index segment crossing a section plane.
#[derive(Clone, Debug, PartialEq)]
pub struct ContourIntersection {
    pub strand_index: usize,
    pub segment_index: usize,
    pub start_residue_index: usize,
    pub end_residue_index: usize,
    pub start_residue_id: i64,
    pub end_residue_id: i64,
    /// Segment interpolation fraction in deposited strand order.
    pub fraction: f64,
    pub projected_height: f64,
    /// Transverse coordinates in the profile's fixed section frame.
    pub transverse_point: [f64; 2],
}

/// One conservative component candidate for one contour intersection.
#[derive(Clone, Debug, PartialEq)]
pub struct ContourComponentHit {
    pub intersection: ContourIntersection,
    pub component_index: usize,
    pub lineage_node_id: Option<usize>,
    pub transverse_distance: f64,
    /// Number of component candidates for this same intersection.
    pub candidate_count: usize,
}

/// All contour evidence for one actual SHT section.
#[derive(Clone, Debug, PartialEq)]
pub struct ContourSliceAssignment {
    pub slice_index: usize,
    pub height: f64,
    pub k: usize,
    pub intersections: Vec<ContourIntersection>,
    pub component_hits: Vec<ContourComponentHit>,
    pub event_kinds: Vec<ComponentEventKind>,
}

/// A residue-index interval touched by an apex section set on one strand.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ContourResidueWindow {
    pub strand_index: usize,
    pub min_segment_index: usize,
    pub max_segment_index: usize,
    pub interval_count: usize,
}

/// An ambiguity-preserving apex summary.  One structure may have multiple
/// windows when separated max-K sections exist; no single axial height is
/// substituted for these contour windows.
#[derive(Clone, Debug, PartialEq)]
pub struct ContourApexWindow {
    pub slice_indices: Vec<usize>,
    pub max_k: usize,
    pub residue_windows: Vec<ContourResidueWindow>,
    pub component_hit_count: usize,
    pub ambiguous_component_hit_count: usize,
    pub event_kinds: Vec<ComponentEventKind>,
}

/// Map every profile section to all ordered strand segments that cross it.
pub fn assign_contour_slices(
    duplex: &Duplex,
    profile: &HelicalProfile,
    settings: ContourAssignmentSettings,
) -> Result<Vec<ContourSliceAssignment>, String> {
    validate_settings(settings)?;
    let strands = ordered_strands(duplex)?;
    let mut output = Vec::with_capacity(profile.slices.len());
    for (slice_index, slice) in profile.slices.iter().enumerate() {
        let mut intersections = Vec::new();
        for (strand_index, strand) in strands.iter().enumerate() {
            for pair in strand.windows(2).enumerate() {
                let (segment_index, residues) = pair;
                let start = &residues[0];
                let end = &residues[1];
                let h0 = dot(start.coordinate, profile.axis);
                let h1 = dot(end.coordinate, profile.axis);
                let Some(fraction) =
                    crossing_fraction(h0, h1, slice.height, settings.height_tolerance)
                else {
                    continue;
                };
                let point = interpolate(start, end, fraction);
                intersections.push(ContourIntersection {
                    strand_index,
                    segment_index,
                    start_residue_index: segment_index,
                    end_residue_index: segment_index + 1,
                    start_residue_id: start.residue_id,
                    end_residue_id: end.residue_id,
                    fraction,
                    projected_height: slice.height,
                    transverse_point: [
                        dot(point, profile.transverse_frame.0),
                        dot(point, profile.transverse_frame.1),
                    ],
                });
            }
        }
        intersections.sort_by(|left, right| {
            left.strand_index
                .cmp(&right.strand_index)
                .then(left.segment_index.cmp(&right.segment_index))
                .then(left.fraction.total_cmp(&right.fraction))
        });
        let mut component_hits = Vec::new();
        for intersection in &intersections {
            let candidates = component_candidates(
                profile,
                slice_index,
                intersection,
                settings.component_distance_tolerance,
            );
            let candidate_count = candidates.len();
            for (component_index, distance) in candidates {
                let lineage_node_id = profile
                    .lineage
                    .nodes
                    .iter()
                    .find(|node| {
                        node.slice_index == slice_index && node.component_index == component_index
                    })
                    .map(|node| node.id);
                component_hits.push(ContourComponentHit {
                    intersection: intersection.clone(),
                    component_index,
                    lineage_node_id,
                    transverse_distance: distance,
                    candidate_count,
                });
            }
        }
        let mut event_kinds = Vec::new();
        for event in &profile.lineage.events {
            let Some(node) = profile.lineage.node(event.node) else {
                continue;
            };
            if node.slice_index == slice_index && !event_kinds.contains(&event.kind) {
                event_kinds.push(event.kind);
            }
        }
        output.push(ContourSliceAssignment {
            slice_index,
            height: slice.height,
            k: slice.components.len(),
            intersections,
            component_hits,
            event_kinds,
        });
    }
    Ok(output)
}

/// Summarize all max-K sections as contour windows.  `minimum_k=3` is the
/// default biological-use threshold for a multipass apex; callers may lower
/// it for diagnostics, but zero is rejected.
pub fn apex_windows(
    assignments: &[ContourSliceAssignment],
    minimum_k: usize,
) -> Result<Vec<ContourApexWindow>, String> {
    if minimum_k == 0 {
        return Err("minimum_k must be positive".into());
    }
    let max_k = assignments.iter().map(|slice| slice.k).max().unwrap_or(0);
    if max_k < minimum_k {
        return Ok(Vec::new());
    }
    let max_slices: Vec<&ContourSliceAssignment> = assignments
        .iter()
        .filter(|slice| slice.k == max_k)
        .collect();
    let mut groups: Vec<Vec<&ContourSliceAssignment>> = Vec::new();
    for slice in max_slices {
        if groups.last().is_some_and(|group| {
            group
                .last()
                .is_some_and(|previous| slice.slice_index == previous.slice_index + 1)
        }) {
            groups.last_mut().expect("checked non-empty").push(slice);
        } else {
            groups.push(vec![slice]);
        }
    }
    Ok(groups
        .iter()
        .map(|group| summarize_window(group, max_k))
        .collect())
}

fn summarize_window(slices: &[&ContourSliceAssignment], max_k: usize) -> ContourApexWindow {
    let slice_indices = slices.iter().map(|slice| slice.slice_index).collect();
    let mut residue_windows = Vec::new();
    for strand_index in 0..2 {
        let intervals: Vec<&ContourIntersection> = slices
            .iter()
            .flat_map(|slice| slice.intersections.iter())
            .filter(|intersection| intersection.strand_index == strand_index)
            .collect();
        if intervals.is_empty() {
            continue;
        }
        residue_windows.push(ContourResidueWindow {
            strand_index,
            min_segment_index: intervals
                .iter()
                .map(|intersection| intersection.segment_index)
                .min()
                .unwrap_or(0),
            max_segment_index: intervals
                .iter()
                .map(|intersection| intersection.segment_index)
                .max()
                .unwrap_or(0),
            interval_count: intervals.len(),
        });
    }
    let component_hit_count = slices.iter().map(|slice| slice.component_hits.len()).sum();
    let ambiguous_component_hit_count = slices
        .iter()
        .flat_map(|slice| slice.component_hits.iter())
        .filter(|hit| hit.candidate_count > 1)
        .count();
    let mut event_kinds = Vec::new();
    for slice in slices {
        for event in &slice.event_kinds {
            if !event_kinds.contains(event) {
                event_kinds.push(*event);
            }
        }
    }
    ContourApexWindow {
        slice_indices,
        max_k,
        residue_windows,
        component_hit_count,
        ambiguous_component_hit_count,
        event_kinds,
    }
}

fn ordered_strands(duplex: &Duplex) -> Result<[Vec<Nucleotide>; 2], String> {
    let mut strands = [Vec::new(), Vec::new()];
    for nucleotide in &duplex.nucleotides {
        if nucleotide.strand_index < 2 {
            strands[nucleotide.strand_index].push(nucleotide.clone());
        }
    }
    if strands.iter().any(|strand| strand.len() < 2) {
        return Err("contour assignment needs at least two ordered residues per strand".into());
    }
    Ok(strands)
}

fn crossing_fraction(h0: f64, h1: f64, target: f64, tolerance: f64) -> Option<f64> {
    if !h0.is_finite() || !h1.is_finite() || !target.is_finite() {
        return None;
    }
    if (h1 - h0).abs() <= tolerance {
        return (target - h0).abs().le(&tolerance).then_some(0.5);
    }
    let lo = h0.min(h1) - tolerance;
    let hi = h0.max(h1) + tolerance;
    if target < lo || target > hi {
        return None;
    }
    Some(((target - h0) / (h1 - h0)).clamp(0.0, 1.0))
}

fn interpolate(start: &Nucleotide, end: &Nucleotide, fraction: f64) -> [f64; 3] {
    [
        start.coordinate[0] + fraction * (end.coordinate[0] - start.coordinate[0]),
        start.coordinate[1] + fraction * (end.coordinate[1] - start.coordinate[1]),
        start.coordinate[2] + fraction * (end.coordinate[2] - start.coordinate[2]),
    ]
}

fn component_candidates(
    profile: &HelicalProfile,
    slice_index: usize,
    intersection: &ContourIntersection,
    tolerance: f64,
) -> Vec<(usize, f64)> {
    let slice = &profile.slices[slice_index];
    let mut candidates = slice
        .components
        .iter()
        .enumerate()
        .filter_map(|(component_index, component)| {
            let centroid = component.centroid()?;
            let radius = (component.area / PI).sqrt() + tolerance;
            let distance = (centroid[0] - intersection.transverse_point[0])
                .hypot(centroid[1] - intersection.transverse_point[1]);
            (distance <= radius).then_some((component_index, distance))
        })
        .collect::<Vec<_>>();
    candidates.sort_by(|left, right| left.1.total_cmp(&right.1).then(left.0.cmp(&right.0)));
    candidates
}

fn validate_settings(settings: ContourAssignmentSettings) -> Result<(), String> {
    if !settings.height_tolerance.is_finite() || settings.height_tolerance < 0.0 {
        return Err("height_tolerance must be finite and non-negative".into());
    }
    if !settings.component_distance_tolerance.is_finite()
        || settings.component_distance_tolerance < 0.0
    {
        return Err("component_distance_tolerance must be finite and non-negative".into());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::Nucleotide;
    use crate::sht::helical::{HelicalSettings, analyze_helical};
    use crate::sht::tube::RasterSettings;

    fn synthetic_looped_duplex() -> Duplex {
        let mut nucleotides = Vec::new();
        for strand_index in 0..2 {
            for residue_index in 0..65 {
                let fraction = residue_index as f64 / 64.0;
                let phi = fraction * 4.0 * PI;
                let center = [10.0 * phi.cos(), 10.0 * phi.sin(), 1.5 * phi];
                let radial = [phi.cos(), phi.sin(), 0.0];
                let coordinate = [
                    center[0] + (strand_index as f64 * 2.0 - 1.0) * 2.2 * radial[0],
                    center[1] + (strand_index as f64 * 2.0 - 1.0) * 2.2 * radial[1],
                    center[2],
                ];
                nucleotides.push(Nucleotide {
                    chain_id: if strand_index == 0 { "A" } else { "B" }.into(),
                    strand_index,
                    residue_id: residue_index as i64,
                    insertion_code: None,
                    component_id: "DA".into(),
                    coordinate,
                    b_factor: None,
                });
            }
        }
        Duplex {
            entry_id: "CONTOUR_LOOP".into(),
            chain_ids: ["A".into(), "B".into()],
            nucleotides,
        }
    }

    #[test]
    fn looped_projection_retains_multiple_contour_intervals() {
        let duplex = synthetic_looped_duplex();
        let profile = analyze_helical(
            &duplex,
            &HelicalSettings {
                requested_slices: 48,
                raster: RasterSettings {
                    tube_radius: 1.0,
                    cell_size: 0.35,
                    ..Default::default()
                },
                ..Default::default()
            },
        )
        .unwrap();
        let assignments = assign_contour_slices(&duplex, &profile, Default::default()).unwrap();
        let multi = assignments
            .iter()
            .filter(|slice| {
                slice
                    .intersections
                    .iter()
                    .filter(|intersection| intersection.strand_index == 0)
                    .count()
                    > 1
            })
            .count();
        assert!(
            multi > 0,
            "projection must retain repeated contour intervals"
        );
        assert!(assignments.iter().any(|slice| {
            slice.intersections.iter().any(|intersection| {
                intersection.start_residue_index < intersection.end_residue_index
            })
        }));
    }

    #[test]
    fn apex_window_preserves_known_residue_ranges_and_ambiguity() {
        let duplex = synthetic_looped_duplex();
        let profile = analyze_helical(
            &duplex,
            &HelicalSettings {
                requested_slices: 40,
                raster: RasterSettings {
                    tube_radius: 1.0,
                    cell_size: 0.35,
                    ..Default::default()
                },
                ..Default::default()
            },
        )
        .unwrap();
        let assignments = assign_contour_slices(&duplex, &profile, Default::default()).unwrap();
        let windows = apex_windows(&assignments, 2).unwrap();
        assert!(!windows.is_empty());
        assert!(windows.iter().all(|window| {
            window.max_k >= 2
                && window.residue_windows.iter().all(|residue_window| {
                    residue_window.min_segment_index <= residue_window.max_segment_index
                        && residue_window.interval_count > 0
                })
        }));
    }

    #[test]
    fn invalid_contour_tolerances_fail_closed() {
        let error = validate_settings(ContourAssignmentSettings {
            height_tolerance: -1.0,
            ..Default::default()
        })
        .unwrap_err();
        assert!(error.contains("height_tolerance"));
        assert!(apex_windows(&[], 0).is_err());
    }
}
