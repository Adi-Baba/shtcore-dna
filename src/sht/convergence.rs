//! Resolution-convergence checks for rasterized helical SHT.
//!
//! The paper pipeline integrates a solid section numerically. A single
//! raster resolution is therefore a measurement setting, not a result.
//! This module evaluates the same duplex at two cell widths and returns
//! quantitative agreement rather than silently trusting the default.
use crate::geom::vec3::{V3, dot, norm};
use crate::io::Duplex;
use crate::sht::helical::{
    HelicalProfile, HelicalSettings, analyze_helical, analyze_helical_with_axis,
};

#[derive(Clone, Copy, Debug)]
pub struct ConvergenceCriteria {
    /// Maximum fractional error in aggregate slice area.
    pub max_relative_area: f64,
    /// Maximum transverse centroid displacement in Å.
    pub max_centroid_distance: f64,
    /// Maximum absolute discrepancy in Q/A, in Å².
    pub max_normalized_moment: f64,
    /// Maximum integrated twist discrepancy in turns.
    pub max_twist_turns: f64,
    /// Maximum integrated projected-winding discrepancy in turns.
    pub max_axis_winding_turns: f64,
    /// Maximum angular drift between the two height axes, in radians.
    /// Axes are oriented here: a sign flip reverses height order and is
    /// rejected rather than treated as the same axis.
    pub max_axis_drift_radians: f64,
    /// Whether an observed K(h) mismatch fails the report.
    pub require_identical_component_counts: bool,
}

impl Default for ConvergenceCriteria {
    fn default() -> Self {
        Self {
            // Provisional envelopes fitted from the first ten curated
            // structures at 0.125 -> 0.0625 Å. Keep component identity
            // strict; these numeric gates are empirical, not axioms.
            max_relative_area: 0.02,
            max_centroid_distance: 0.10,
            max_normalized_moment: 5.0,
            max_twist_turns: 0.001,
            max_axis_winding_turns: 0.001,
            max_axis_drift_radians: 1e-6,
            require_identical_component_counts: true,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct ConvergenceSettings {
    /// Fine cell width = coarse width / refinement_factor.
    pub refinement_factor: f64,
    pub criteria: ConvergenceCriteria,
}

impl Default for ConvergenceSettings {
    fn default() -> Self {
        Self {
            refinement_factor: 2.0,
            criteria: ConvergenceCriteria::default(),
        }
    }
}

#[derive(Clone, Debug)]
pub struct SliceDisagreement {
    pub slice_index: usize,
    pub height: f64,
    pub coarse_k: usize,
    pub fine_k: usize,
}

#[derive(Clone, Debug)]
pub struct ConvergenceReport {
    pub coarse_cell_size: f64,
    pub fine_cell_size: f64,
    pub coarse_axis: V3,
    pub fine_axis: V3,
    pub axis_drift_radians: f64,
    pub coarse_slices: usize,
    pub fine_slices: usize,
    pub component_count_disagreements: Vec<SliceDisagreement>,
    pub max_relative_area: f64,
    pub max_centroid_distance: f64,
    pub max_normalized_moment_difference: f64,
    pub twist_turn_delta: f64,
    pub axis_winding_turn_delta: f64,
    pub passes: bool,
}

/// Run the paper tube model at its requested raster resolution and at
/// a finer one, returning the coarse profile and a resolution report.
pub fn analyze_with_convergence(
    duplex: &Duplex,
    settings: &HelicalSettings,
    convergence: ConvergenceSettings,
) -> Result<(HelicalProfile, ConvergenceReport), String> {
    validate(convergence)?;
    let coarse = analyze_helical(duplex, settings)?;
    let mut fine_settings = settings.clone();
    fine_settings.raster.cell_size /= convergence.refinement_factor;
    // Freeze the coarse axis. Re-running the anisotropy search at the
    // finer raster could otherwise select a different height axis and
    // turn axis drift into a fake resolution-convergence signal.
    let fine = analyze_helical_with_axis(duplex, &fine_settings, Some(coarse.axis))?;
    let report = compare(&coarse, &fine, convergence.criteria)?;
    Ok((coarse, report))
}

/// Compare two same-parameter profiles that differ only in numerical
/// section resolution. This is public so externally generated profiles
/// can use the same acceptance logic.
pub fn compare(
    coarse: &HelicalProfile,
    fine: &HelicalProfile,
    criteria: ConvergenceCriteria,
) -> Result<ConvergenceReport, String> {
    validate_criteria(criteria)?;
    let coarse_cell_size = coarse.cell_size;
    let fine_cell_size = fine.cell_size;
    let axis_drift_radians = axis_drift(coarse.axis, fine.axis)?;
    if axis_drift_radians > criteria.max_axis_drift_radians {
        return Err(format!(
            "coarse and fine analyses use different height axes ({axis_drift_radians:.6e} rad apart, limit {:.6e} rad)",
            criteria.max_axis_drift_radians
        ));
    }
    let paired = coarse.slices.len().min(fine.slices.len());
    let mut count_disagreements = Vec::new();
    let mut max_relative_area = 0.0f64;
    let mut max_centroid_distance = 0.0f64;
    let mut max_normalized_moment_difference = 0.0f64;
    for i in 0..paired {
        let left = &coarse.slices[i];
        let right = &fine.slices[i];
        if (left.height - right.height).abs() > 1e-9 {
            return Err("cannot compare profiles sampled at different heights".into());
        }
        if left.components.len() != right.components.len() {
            count_disagreements.push(SliceDisagreement {
                slice_index: i,
                height: left.height,
                coarse_k: left.components.len(),
                fine_k: right.components.len(),
            });
        }
        let area_scale = right.aggregate.area.abs().max(1e-12);
        max_relative_area =
            max_relative_area.max((left.aggregate.area - right.aggregate.area).abs() / area_scale);
        max_centroid_distance = max_centroid_distance.max(
            (left.centroid[0] - right.centroid[0]).hypot(left.centroid[1] - right.centroid[1]),
        );
        for (l, r) in [
            (left.aggregate.qxx, right.aggregate.qxx),
            (left.aggregate.qyy, right.aggregate.qyy),
            (left.aggregate.qxy, right.aggregate.qxy),
        ] {
            let ln = l / left.aggregate.area.max(1e-12);
            let rn = r / right.aggregate.area.max(1e-12);
            max_normalized_moment_difference =
                max_normalized_moment_difference.max((ln - rn).abs());
        }
    }
    if coarse.slices.len() != fine.slices.len() {
        return Err("coarse and fine analyses retained different slice counts".into());
    }
    let twist_turn_delta = (coarse.twist_turns - fine.twist_turns).abs();
    let axis_winding_turn_delta = (coarse.axis_winding_turns - fine.axis_winding_turns).abs();
    let passes = max_relative_area <= criteria.max_relative_area
        && max_centroid_distance <= criteria.max_centroid_distance
        && max_normalized_moment_difference <= criteria.max_normalized_moment
        && twist_turn_delta <= criteria.max_twist_turns
        && axis_winding_turn_delta <= criteria.max_axis_winding_turns
        && (!criteria.require_identical_component_counts || count_disagreements.is_empty());
    Ok(ConvergenceReport {
        coarse_cell_size,
        fine_cell_size,
        coarse_axis: coarse.axis,
        fine_axis: fine.axis,
        axis_drift_radians,
        coarse_slices: coarse.slices.len(),
        fine_slices: fine.slices.len(),
        component_count_disagreements: count_disagreements,
        max_relative_area,
        max_centroid_distance,
        max_normalized_moment_difference,
        twist_turn_delta,
        axis_winding_turn_delta,
        passes,
    })
}

/// Oriented angle between two height axes in radians.
fn axis_drift(left: V3, right: V3) -> Result<f64, String> {
    let left_norm = norm(left);
    let right_norm = norm(right);
    if !left_norm.is_finite() || left_norm <= 0.0 || !right_norm.is_finite() || right_norm <= 0.0 {
        return Err("cannot compare profiles with degenerate height axes".into());
    }
    let cosine = (dot(left, right) / (left_norm * right_norm)).clamp(-1.0, 1.0);
    Ok(cosine.acos())
}

fn validate(settings: ConvergenceSettings) -> Result<(), String> {
    if !settings.refinement_factor.is_finite() || settings.refinement_factor <= 1.0 {
        return Err("refinement_factor must be finite and greater than one".into());
    }
    validate_criteria(settings.criteria)
}

fn validate_criteria(criteria: ConvergenceCriteria) -> Result<(), String> {
    for (name, value) in [
        ("max_relative_area", criteria.max_relative_area),
        ("max_centroid_distance", criteria.max_centroid_distance),
        ("max_normalized_moment", criteria.max_normalized_moment),
        ("max_twist_turns", criteria.max_twist_turns),
        ("max_axis_winding_turns", criteria.max_axis_winding_turns),
        ("max_axis_drift_radians", criteria.max_axis_drift_radians),
    ] {
        if !value.is_finite() || value < 0.0 {
            return Err(format!("{name} must be finite and non-negative"));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::{Duplex, Nucleotide};
    use crate::sht::tube::RasterSettings;

    fn duplex() -> Duplex {
        let mut nucleotides = Vec::new();
        for i in 0..15 {
            let t = i as f64 * 2.0 * std::f64::consts::PI / 10.5;
            for strand in 0..2 {
                let a = t + strand as f64 * std::f64::consts::PI;
                nucleotides.push(Nucleotide {
                    chain_id: if strand == 0 { "A".into() } else { "B".into() },
                    strand_index: strand,
                    residue_id: i as i64,
                    insertion_code: None,
                    component_id: "DA".into(),
                    coordinate: [6.0 * a.cos(), 6.0 * a.sin(), i as f64 * 3.4],
                    b_factor: None,
                });
            }
        }
        Duplex {
            entry_id: "C".into(),
            chain_ids: ["A".into(), "B".into()],
            nucleotides,
        }
    }

    #[test]
    fn refined_straight_helix_converges_under_relaxed_prespecified_gate() {
        let (profile, report) = analyze_with_convergence(
            &duplex(),
            &HelicalSettings {
                requested_slices: 30,
                raster: RasterSettings {
                    tube_radius: 0.5,
                    cell_size: 0.25,
                    ..Default::default()
                },
                ..Default::default()
            },
            ConvergenceSettings {
                refinement_factor: 2.0,
                criteria: ConvergenceCriteria {
                    max_relative_area: 0.25,
                    max_centroid_distance: 0.5,
                    max_normalized_moment: 1.0,
                    max_twist_turns: 0.25,
                    max_axis_winding_turns: 0.25,
                    max_axis_drift_radians: 1e-6,
                    require_identical_component_counts: true,
                },
            },
        )
        .unwrap();
        assert_eq!(profile.slices.len(), 30);
        assert!(report.passes, "report={report:?}");
        assert!(report.component_count_disagreements.is_empty());
    }

    #[test]
    fn compare_rejects_axis_drift() {
        let settings = HelicalSettings {
            requested_slices: 8,
            raster: RasterSettings {
                tube_radius: 0.5,
                cell_size: 0.5,
                ..Default::default()
            },
            ..Default::default()
        };
        let profile = analyze_helical(&duplex(), &settings).unwrap();
        let mut drifted = profile.clone();
        drifted.axis = [0.0, 1.0, 0.0];
        let error = compare(&profile, &drifted, ConvergenceCriteria::default()).unwrap_err();
        assert!(error.contains("different height axes"), "{error}");
    }

    #[test]
    fn convergence_freezes_axis_for_anisotropy_search() {
        use crate::sht::helical::{HelicalAxisChoice, RawAxisSearchSettings};

        let settings = HelicalSettings {
            requested_slices: 6,
            axis: HelicalAxisChoice::RawAnisotropy,
            raw_axis_search: RawAxisSearchSettings {
                candidate_directions: 4,
                refinement_rounds: 1,
                refinement_directions: 2,
                evaluation_slices: 3,
                initial_step: 0.2,
            },
            raster: RasterSettings {
                tube_radius: 0.5,
                cell_size: 0.5,
                ..Default::default()
            },
            ..Default::default()
        };
        let (_, report) = analyze_with_convergence(
            &duplex(),
            &settings,
            ConvergenceSettings {
                refinement_factor: 2.0,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(report.fine_axis, report.coarse_axis);
        assert!(
            report.axis_drift_radians <= 1e-12,
            "axis drift must be zero when frozen: {:?}",
            report.axis_drift_radians
        );
    }

    #[test]
    fn invalid_refinement_fails_closed() {
        assert!(
            analyze_with_convergence(
                &duplex(),
                &HelicalSettings {
                    requested_slices: 4,
                    ..Default::default()
                },
                ConvergenceSettings {
                    refinement_factor: 1.0,
                    ..Default::default()
                },
            )
            .is_err()
        );
    }
}
