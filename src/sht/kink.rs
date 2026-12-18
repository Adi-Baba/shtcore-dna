//! Kink detection on a paired C4' duplex centerline.
//!
//! This module implements the geometry frozen in
//! `docs/kink-lineage-study.md`: pairwise strand midpoints, a centered
//! 3-residue moving average, Menger curvature on every interior triplet,
//! and a peak/median prominence. It deliberately does not reuse the old
//! per-slice section-centroid curvature: that quantity mixed raster noise
//! into the signal and has different units.
//!
//! The primary use is to place one kink residue per structure so lineage
//! events can be tested against it. Nothing here claims flexibility or
//! causal protein action; it is a static geometric descriptor.

use crate::geom::vec3::{V3, add, cross, norm, scale, sub};
use crate::sht::geometry::smooth_centerline;

/// Frozen smoothing window in residues (centered, odd).
pub const DEFAULT_SMOOTHING_WINDOW: usize = 3;
/// Frozen binary prominence threshold inherited from the bend protocol.
pub const KINK_PROMINENCE_THRESHOLD: f64 = 2.0;
/// Only protects the `max / median` ratio from exact zero. It is a
/// numerical guard, not a physical curvature cutoff.
pub const CURVATURE_RATIO_FLOOR: f64 = 1e-12;

/// Kink summary for one duplex centerline.
#[derive(Clone, Copy, Debug)]
pub struct KinkMetrics {
    /// Number of paired centerline samples.
    pub points: usize,
    /// Mean Menger curvature over interior triplets, in Å⁻¹.
    pub mean_curvature: f64,
    /// Maximum Menger curvature, in Å⁻¹.
    pub max_curvature: f64,
    /// Median Menger curvature over interior triplets, in Å⁻¹.
    pub median_curvature: f64,
    /// `max / median`, or `1.0` for an exactly straight centerline.
    pub prominence: f64,
    /// `prominence >= 2.0` with a non-zero maximum.
    pub kink_present: bool,
    /// Centerline sample index of maximum curvature.
    pub kink_residue: usize,
}

/// Pairwise midpoint centerline, truncated to the shorter strand.
///
/// The study protocol freezes "up to the shorter strand" so a terminal
/// overhang cannot pair across strands. Input order is residue order.
pub fn paired_centerline(strands: &[Vec<V3>; 2]) -> Result<Vec<V3>, String> {
    let points = strands[0].len().min(strands[1].len());
    if points < 2 {
        return Err("kink centerline needs at least two paired residues".into());
    }
    Ok((0..points)
        .map(|i| scale(add(strands[0][i], strands[1][i]), 0.5))
        .collect())
}

/// Menger curvature for every interior triplet.
///
/// For a triangle with sides `a`, `b`, `c` and area `A`,
/// `k = 4 A / (a b c)`. With `cross(a, b)` equal to `2 A`, the
/// implementation evaluates `2 |a × b| / (|a| |b| |c|)`. Collinear or
/// degenerate triplets return `0.0` instead of `NaN`.
pub fn menger_curvature(points: &[V3]) -> Result<Vec<f64>, String> {
    if points.len() < 3 {
        return Err("menger curvature needs at least three points".into());
    }
    let mut out = Vec::with_capacity(points.len() - 2);
    for window in points.windows(3) {
        let first = sub(window[1], window[0]);
        let second = sub(window[2], window[1]);
        let chord = sub(window[2], window[0]);
        let denominator = norm(first) * norm(second) * norm(chord);
        if !denominator.is_finite() || denominator <= 0.0 {
            out.push(0.0);
            continue;
        }
        let doubled_area = norm(cross(first, second));
        let curvature = 2.0 * doubled_area / denominator;
        out.push(if curvature.is_finite() {
            curvature
        } else {
            0.0
        });
    }
    Ok(out)
}

/// Median of finite values. `None` for an empty or all-non-finite input.
pub fn median(values: &[f64]) -> Option<f64> {
    let mut finite: Vec<f64> = values.iter().copied().filter(|v| v.is_finite()).collect();
    if finite.is_empty() {
        return None;
    }
    finite.sort_by(f64::total_cmp);
    let mid = finite.len() / 2;
    Some(if finite.len().is_multiple_of(2) {
        0.5 * (finite[mid - 1] + finite[mid])
    } else {
        finite[mid]
    })
}

/// Full frozen kink analysis. `window` must be odd and at least three.
pub fn analyze_kink(strands: &[Vec<V3>; 2], window: usize) -> Result<KinkMetrics, String> {
    let centerline = paired_centerline(strands)?;
    if centerline.len() < 4 {
        return Err("kink analysis needs at least four paired residues".into());
    }
    let smoothed = smooth_centerline(&centerline, window)?;
    let curvature = menger_curvature(&smoothed)?;
    let max_curvature = curvature.iter().copied().fold(0.0, f64::max);
    let mean_curvature = curvature.iter().sum::<f64>() / curvature.len() as f64;
    let median_curvature =
        median(&curvature).ok_or("kink curvature has no finite interior values")?;
    let prominence = if max_curvature <= CURVATURE_RATIO_FLOOR {
        // An exactly straight trace has no peak to promote.
        1.0
    } else {
        max_curvature / median_curvature.max(CURVATURE_RATIO_FLOOR)
    };
    let peak_offset = curvature
        .iter()
        .enumerate()
        .max_by(|(_, left), (_, right)| left.total_cmp(right))
        .map(|(index, _)| index)
        .ok_or("kink curvature has no interior maximum")?;
    Ok(KinkMetrics {
        points: centerline.len(),
        mean_curvature,
        max_curvature,
        median_curvature,
        prominence,
        kink_present: prominence >= KINK_PROMINENCE_THRESHOLD
            && max_curvature > CURVATURE_RATIO_FLOOR,
        // Curvature index `i` is the triplet centred on sample `i + 1`.
        kink_residue: peak_offset + 1,
    })
}

/// Nearest centerline residue to a section component.
///
/// The section lives in the orthonormal frame `(u, v, axis)`. Reconstruct
/// the component centroid in that frame and choose the closest centerline
/// point in the same three coordinates:
///
/// `d_i² = (h_i - h)² + (u_i - c_u)² + (v_i - c_v)²`.
///
/// A height-only projection is many-to-one for bent and wrapped duplexes,
/// so it cannot identify a residue unambiguously. This full-frame distance
/// keeps the height term and uses the in-plane position to break the
/// folding ambiguity. Ties resolve to the lower residue index.
pub fn nearest_section_residue(
    centerline: &[V3],
    axis: V3,
    frame: (V3, V3),
    height: f64,
    centroid: [f64; 2],
) -> Option<usize> {
    if !height.is_finite() || !centroid[0].is_finite() || !centroid[1].is_finite() {
        return None;
    }
    let target = add(
        add(scale(frame.0, centroid[0]), scale(frame.1, centroid[1])),
        scale(axis, height),
    );
    let mut best: Option<(usize, f64)> = None;
    for (index, point) in centerline.iter().enumerate() {
        let distance = norm(sub(*point, target));
        if !distance.is_finite() {
            continue;
        }
        best = match best {
            None => Some((index, distance)),
            Some((best_index, best_distance))
                if distance < best_distance
                    || (distance == best_distance && index < best_index) =>
            {
                Some((index, distance))
            }
            other => other,
        };
    }
    best.map(|(index, _)| index)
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

    #[test]
    fn straight_centerline_has_zero_curvature_and_no_kink() {
        let metrics = analyze_kink(&straight_duplex(24), DEFAULT_SMOOTHING_WINDOW).unwrap();
        assert!(metrics.max_curvature <= CURVATURE_RATIO_FLOOR);
        assert_eq!(metrics.prominence, 1.0);
        assert!(!metrics.kink_present);
    }

    #[test]
    fn kinked_fixture_has_a_prominent_central_peak() {
        let strands = kinked_duplex(72, 0.9, 0.4, 0.6).unwrap();
        let metrics = analyze_kink(&strands, DEFAULT_SMOOTHING_WINDOW).unwrap();
        assert!(metrics.kink_present, "{metrics:?}");
        assert!(metrics.prominence >= KINK_PROMINENCE_THRESHOLD);
        assert!(metrics.max_curvature > metrics.median_curvature);
        let middle = metrics.points / 2;
        assert!(
            metrics.kink_residue.abs_diff(middle) <= 8,
            "peak {} should be near the transition centre {middle}",
            metrics.kink_residue
        );
    }

    #[test]
    fn menger_curvature_matches_a_quarter_circle() {
        // Radius 10 Å quarter circle sampled densely: kappa = 0.1 Å⁻¹.
        let points: Vec<V3> = (0..=40)
            .map(|i| {
                let theta = std::f64::consts::FRAC_PI_2 * i as f64 / 40.0;
                [10.0 * theta.cos(), 10.0 * theta.sin(), 0.0]
            })
            .collect();
        let curvature = menger_curvature(&points).unwrap();
        for value in curvature {
            assert!((value - 0.1).abs() < 0.01, "{value}");
        }
    }

    #[test]
    fn paired_centerline_truncates_to_the_shorter_strand() {
        let mut strands = straight_duplex(10);
        strands[0].push([-3.0, 0.0, 100.0]);
        let centerline = paired_centerline(&strands).unwrap();
        assert_eq!(centerline.len(), 10);
    }

    #[test]
    fn nearest_section_residue_uses_height_and_transverse_position() {
        // Two centerline points share the same projected height but sit
        // at opposite transverse positions. Height alone cannot choose
        // between them; the in-plane term must.
        let axis = [0.0, 0.0, 1.0];
        let frame = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let centerline = [[5.0, 0.0, 1.0], [-5.0, 0.0, 1.0]];
        assert_eq!(
            nearest_section_residue(&centerline, axis, frame, 1.0, [-4.0, 0.0]),
            Some(1)
        );
        assert_eq!(
            nearest_section_residue(&centerline, axis, frame, 1.0, [4.0, 0.0]),
            Some(0)
        );
        assert_eq!(
            nearest_section_residue(&centerline, axis, frame, f64::NAN, [0.0, 0.0]),
            None
        );
    }
}
