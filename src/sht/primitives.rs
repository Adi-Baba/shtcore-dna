//! Frame-invariant C4′ centerline primitives for the incremental-validity
//! study (`docs/incremental-validity-study.md`).
//!
//! These descriptors are deliberately computed from the same paired,
//! 3-residue-smoothed centerline as the frozen kink metric. The only change
//! relative to that study is the feature set: sharpness, curvature
//! dispersion, out-of-plane torsion, and planar coherence of the bend
//! direction. Nothing here claims flexibility, causality, or contact.

use crate::geom::vec3::{V3, cross, dot, norm, normalize, scale, sub};
use crate::sht::geometry::smooth_centerline;
use crate::sht::kink::{CURVATURE_RATIO_FLOOR, median, menger_curvature, paired_centerline};

/// Frozen smoothing window in residues (centered, odd).
pub const PRIMITIVE_SMOOTHING_WINDOW: usize = 3;
/// Minimum paired centerline length for the frozen primitive set.
pub const MIN_PRIMITIVE_POINTS: usize = 8;

/// Frozen primitive summary for one duplex centerline.
#[derive(Clone, Copy, Debug)]
pub struct CenterlinePrimitives {
    pub points: usize,
    pub mean_curvature: f64,
    pub max_curvature: f64,
    pub median_curvature: f64,
    pub curvature_sd: f64,
    pub prominence: f64,
    pub torsion_abs_mean: f64,
    pub bend_direction_coherence: f64,
}

/// Full frozen primitive analysis. `window` must be odd and at least three.
pub fn analyze_primitives(
    strands: &[Vec<V3>; 2],
    window: usize,
) -> Result<CenterlinePrimitives, String> {
    if window < 3 || window.is_multiple_of(2) {
        return Err("primitive smoothing window must be odd and at least three".into());
    }
    let centerline = paired_centerline(strands)?;
    if centerline.len() < MIN_PRIMITIVE_POINTS {
        return Err(format!(
            "primitive analysis needs at least {MIN_PRIMITIVE_POINTS} paired residues"
        ));
    }
    let smoothed = smooth_centerline(&centerline, window)?;
    let curvature = menger_curvature(&smoothed)?;
    let count = curvature.len();
    let mean_curvature = curvature.iter().sum::<f64>() / count as f64;
    let max_curvature = curvature.iter().copied().fold(0.0, f64::max);
    let median_curvature =
        median(&curvature).ok_or("primitive curvature has no finite interior values")?;
    let variance = curvature
        .iter()
        .map(|value| (value - mean_curvature).powi(2))
        .sum::<f64>()
        / count as f64;
    let prominence = if max_curvature <= CURVATURE_RATIO_FLOOR {
        1.0
    } else {
        max_curvature / median_curvature.max(CURVATURE_RATIO_FLOOR)
    };
    Ok(CenterlinePrimitives {
        points: centerline.len(),
        mean_curvature,
        max_curvature,
        median_curvature,
        curvature_sd: variance.sqrt(),
        prominence,
        torsion_abs_mean: torsion_abs_mean(&smoothed)?,
        bend_direction_coherence: bend_direction_coherence(&smoothed),
    })
}

/// Numerical floor for rejecting near-degenerate tangent cross products and
/// near-zero bend vectors. Tangents are unit vectors, so this is dimensionless.
pub const DEGENERATE_EPS: f64 = 1e-9;

/// Mean absolute discrete torsion of a polyline, in radians.
///
/// Unit tangents `t_i` and unit binormals `b_i = normalize(t_i × t_{i+1})`
/// are formed first. The feature is the mean angle between consecutive
/// binormals. It is zero for a planar curve and increases with non-planar
/// twisting. Near-parallel tangents are skipped rather than normalized from
/// floating-point noise.
pub fn torsion_abs_mean(points: &[V3]) -> Result<f64, String> {
    if points.len() < 4 {
        return Err("torsion needs at least four points".into());
    }
    let tangents: Vec<V3> = points
        .windows(2)
        .filter_map(|window| normalize(sub(window[1], window[0])))
        .collect();
    if tangents.len() < 3 {
        return Err("torsion needs at least three non-degenerate tangents".into());
    }
    let mut binormals = Vec::new();
    for window in tangents.windows(2) {
        let axis = cross(window[0], window[1]);
        if norm(axis) <= DEGENERATE_EPS {
            continue;
        }
        if let Some(binormal) = normalize(axis) {
            binormals.push(binormal);
        }
    }
    if binormals.len() < 2 {
        return Ok(0.0);
    }
    let total: f64 = binormals
        .windows(2)
        .map(|window| dot(window[0], window[1]).clamp(-1.0, 1.0).acos())
        .sum();
    Ok(total / (binormals.len() - 1) as f64)
}

/// Mean resultant length of the interior bend directions, in `[0, 1]`.
///
/// For a triplet, the bend direction is the component of
/// `t_out - t_in` perpendicular to `t_in`. A straight or degenerate triplet
/// contributes nothing. `0.0` means no non-degenerate bend (or no coherent
/// direction); `1.0` means every bend points the same way.
pub fn bend_direction_coherence(points: &[V3]) -> f64 {
    if points.len() < 3 {
        return 0.0;
    }
    let mut sum = [0.0; 3];
    let mut count = 0usize;
    for window in points.windows(3) {
        let Some(t_in) = normalize(sub(window[1], window[0])) else {
            continue;
        };
        let Some(t_out) = normalize(sub(window[2], window[1])) else {
            continue;
        };
        let delta = sub(t_out, t_in);
        if norm(delta) <= DEGENERATE_EPS {
            continue;
        }
        let perpendicular = sub(delta, scale(t_in, dot(delta, t_in)));
        let Some(direction) = normalize(perpendicular) else {
            continue;
        };
        sum[0] += direction[0];
        sum[1] += direction[1];
        sum[2] += direction[2];
        count += 1;
    }
    if count == 0 {
        return 0.0;
    }
    let mean = [
        sum[0] / count as f64,
        sum[1] / count as f64,
        sum[2] / count as f64,
    ];
    norm(mean).min(1.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sht::geometry::kinked_duplex;

    fn straight_duplex(points: usize) -> [Vec<V3>; 2] {
        let mut strands = [Vec::new(), Vec::new()];
        for i in 0..points {
            let z = i as f64 * 3.4;
            strands[0].push([-3.0, 0.0, z]);
            strands[1].push([3.0, 0.0, z]);
        }
        strands
    }

    fn planar_circle(points: usize) -> Vec<V3> {
        (0..points)
            .map(|i| {
                let theta = 2.0 * std::f64::consts::PI * i as f64 / points as f64;
                [10.0 * theta.cos(), 10.0 * theta.sin(), 0.0]
            })
            .collect()
    }

    #[test]
    fn straight_centerline_has_zero_dispersion_torsion_and_coherence() {
        let primitives =
            analyze_primitives(&straight_duplex(24), PRIMITIVE_SMOOTHING_WINDOW).unwrap();
        assert!(primitives.mean_curvature <= CURVATURE_RATIO_FLOOR);
        assert!(primitives.curvature_sd <= CURVATURE_RATIO_FLOOR);
        assert_eq!(primitives.prominence, 1.0);
        assert_eq!(primitives.torsion_abs_mean, 0.0);
        assert_eq!(primitives.bend_direction_coherence, 0.0);
    }

    #[test]
    fn planar_bend_has_coherent_direction_and_closed_loop_does_not() {
        // A C-shaped parabola bends in one global direction.
        let parabola: Vec<V3> = (0..64)
            .map(|i| {
                let x = -5.0 + 10.0 * i as f64 / 63.0;
                [x, 0.1 * x * x, 0.0]
            })
            .collect();
        let coherence = bend_direction_coherence(&parabola);
        assert!(
            coherence > 0.8,
            "C-shape should be coherent, got {coherence}"
        );
        // A closed circle rotates its bend direction through a full turn, so
        // the global mean resultant length is near zero.
        let circle = planar_circle(64);
        assert!(bend_direction_coherence(&circle) < 0.1);
        assert!(torsion_abs_mean(&circle).unwrap() < 1e-6);
    }

    #[test]
    fn out_of_plane_helix_has_positive_torsion() {
        let points: Vec<V3> = (0..64)
            .map(|i| {
                let theta = 0.3 * i as f64;
                [5.0 * theta.cos(), 5.0 * theta.sin(), 2.0 * theta]
            })
            .collect();
        let torsion = torsion_abs_mean(&points).unwrap();
        assert!(
            torsion > 0.01,
            "helix torsion should be positive: {torsion}"
        );
    }

    #[test]
    fn kinked_fixture_keeps_a_prominent_peak() {
        let strands = kinked_duplex(72, 0.9, 0.4, 0.6).unwrap();
        let primitives = analyze_primitives(&strands, PRIMITIVE_SMOOTHING_WINDOW).unwrap();
        assert!(primitives.prominence >= 2.0, "{primitives:?}");
        assert!(primitives.max_curvature > primitives.median_curvature);
        assert!((0.0..=1.0).contains(&primitives.bend_direction_coherence));
    }

    #[test]
    fn too_short_centerline_is_rejected() {
        let error =
            analyze_primitives(&straight_duplex(7), PRIMITIVE_SMOOTHING_WINDOW).unwrap_err();
        assert!(error.contains("at least 8"));
    }

    #[test]
    fn even_smoothing_window_is_rejected() {
        let error = analyze_primitives(&straight_duplex(24), 4).unwrap_err();
        assert!(error.contains("odd"));
    }

    #[test]
    fn primitives_are_rigid_motion_invariant() {
        let strands = kinked_duplex(40, 0.7, 0.3, 0.5).unwrap();
        let base = analyze_primitives(&strands, PRIMITIVE_SMOOTHING_WINDOW).unwrap();
        // Rotate about z by 0.7 rad, then translate.
        let (sin, cos) = 0.7_f64.sin_cos();
        let transform = |point: V3| {
            [
                cos * point[0] - sin * point[1] + 11.0,
                sin * point[0] + cos * point[1] - 4.0,
                point[2] + 7.0,
            ]
        };
        let moved = [
            strands[0]
                .iter()
                .copied()
                .map(transform)
                .collect::<Vec<_>>(),
            strands[1]
                .iter()
                .copied()
                .map(transform)
                .collect::<Vec<_>>(),
        ];
        let rotated = analyze_primitives(&moved, PRIMITIVE_SMOOTHING_WINDOW).unwrap();
        assert!((base.mean_curvature - rotated.mean_curvature).abs() < 1e-9);
        assert!((base.max_curvature - rotated.max_curvature).abs() < 1e-9);
        assert!((base.curvature_sd - rotated.curvature_sd).abs() < 1e-9);
        assert!((base.torsion_abs_mean - rotated.torsion_abs_mean).abs() < 1e-6);
        assert!((base.bend_direction_coherence - rotated.bend_direction_coherence).abs() < 1e-9);
        // Raw prominence is ill-conditioned when the median curvature is
        // numerically zero; the frozen model uses log1p(prominence).
        let base_log = (1.0 + base.prominence).ln();
        let rotated_log = (1.0 + rotated.prominence).ln();
        assert!((base_log - rotated_log).abs() < 1e-6);
    }
}
