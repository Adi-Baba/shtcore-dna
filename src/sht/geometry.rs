//! Deterministic geometric DNA shape families for SHT fixtures.
//!
//! These constructors are mathematical ground truth, not atomistic models.
//! They make the shape assumptions in the validation docs executable: local
//! B/A/Z-like duplexes, a transported superhelix, a localized bend, and a
//! nucleosome-like wrapped coil.  Every function preserves residue order and
//! returns the two strands separately so tube sections and writhe can be
//! tested without a centroid proxy.

use crate::geom::axis::pca_axis;
use crate::geom::vec3::{V3, add, cross, dot, norm, normalize, scale, sub};
use crate::sht::frame::transverse_frame;

const TAU: f64 = 2.0 * std::f64::consts::PI;

/// Parameters shared by local double-helix families.
#[derive(Clone, Copy, Debug)]
pub struct DuplexHelixParams {
    /// Number of ordered samples per strand.
    pub points: usize,
    /// Rise per sample in Å.
    pub rise: f64,
    /// Strand radius in Å.
    pub radius: f64,
    /// Base-pair samples per local turn.
    pub bp_per_turn: f64,
    /// +1 for the crate's right-handed reference, -1 for its mirror.
    pub handedness: f64,
    /// Common phase offset in radians.
    pub phase: f64,
}

/// Independent signs for the transported centreline and local duplex twist.
#[derive(Clone, Copy, Debug)]
pub struct SuperhelixHandedness {
    pub superhelix: f64,
    pub local: f64,
}

impl Default for DuplexHelixParams {
    fn default() -> Self {
        Self {
            points: 64,
            rise: 3.4,
            radius: 7.0,
            bp_per_turn: 10.5,
            handedness: 1.0,
            phase: 0.0,
        }
    }
}

fn validate_local(params: DuplexHelixParams) -> Result<(), String> {
    if params.points < 2 {
        return Err("duplex shape needs at least two samples".into());
    }
    for (name, value) in [
        ("rise", params.rise),
        ("radius", params.radius),
        ("bp_per_turn", params.bp_per_turn),
        ("handedness", params.handedness),
        ("phase", params.phase),
    ] {
        if !value.is_finite() {
            return Err(format!("{name} must be finite"));
        }
    }
    if params.rise <= 0.0 || params.radius <= 0.0 || params.bp_per_turn <= 0.0 {
        return Err("rise, radius, and bp_per_turn must be positive".into());
    }
    if params.handedness == 0.0 {
        return Err("handedness must be non-zero".into());
    }
    Ok(())
}

fn local_duplex(params: DuplexHelixParams, zigzag: bool) -> Result<[Vec<V3>; 2], String> {
    validate_local(params)?;
    let mut strands = [
        Vec::with_capacity(params.points),
        Vec::with_capacity(params.points),
    ];
    let sign = params.handedness.signum();
    for i in 0..params.points {
        let phase = params.phase + sign * i as f64 / params.bp_per_turn * TAU;
        let alternation = if zigzag && i % 2 == 1 { -1.0 } else { 1.0 };
        let radial_scale = if zigzag {
            1.0 + 0.08 * alternation
        } else {
            1.0
        };
        for (strand_index, strand) in strands.iter_mut().enumerate() {
            let a = phase + strand_index as f64 * std::f64::consts::PI;
            strand.push([
                params.radius * radial_scale * a.cos(),
                params.radius * radial_scale * a.sin(),
                i as f64 * params.rise,
            ]);
        }
    }
    Ok(strands)
}

/// Canonical B-DNA-like double helix (10.5 samples/turn, 3.4 Å rise).
pub fn b_dna(points: usize) -> Result<[Vec<V3>; 2], String> {
    local_duplex(
        DuplexHelixParams {
            points,
            ..DuplexHelixParams::default()
        },
        false,
    )
}

/// A-DNA-like double helix.  The larger radius and smaller rise are explicit
/// fixture parameters, not a claim that C4' coordinates reproduce an A-form
/// crystal structure.
pub fn a_dna(points: usize) -> Result<[Vec<V3>; 2], String> {
    local_duplex(
        DuplexHelixParams {
            points,
            rise: 2.6,
            radius: 11.0,
            bp_per_turn: 11.0,
            ..DuplexHelixParams::default()
        },
        false,
    )
}

/// Z-DNA-like left-handed zig-zag duplex.  Alternating radius is a minimal
/// geometric proxy for the backbone zig-zag and is intentionally exposed as
/// a separate class from a smooth B-form helix.
pub fn z_dna(points: usize) -> Result<[Vec<V3>; 2], String> {
    local_duplex(
        DuplexHelixParams {
            points,
            rise: 3.7,
            radius: 6.5,
            bp_per_turn: 12.0,
            handedness: -1.0,
            ..DuplexHelixParams::default()
        },
        true,
    )
}

/// Transport a local duplex around a uniform superhelical centreline.
///
/// `turns` is the centreline turn count, `radius` is its radial scale, and
/// `pitch_per_turn` is its axial advance per centreline turn.  The local
/// duplex phase is measured by sample index, so changing the superhelix does
/// not silently change the local helical class.
pub fn superhelix(
    points: usize,
    turns: f64,
    radius: f64,
    pitch_per_turn: f64,
    local_radius: f64,
    local_bp_per_turn: f64,
    handedness: f64,
) -> Result<[Vec<V3>; 2], String> {
    superhelix_with_local_handedness(
        points,
        turns,
        radius,
        pitch_per_turn,
        local_radius,
        local_bp_per_turn,
        SuperhelixHandedness {
            superhelix: handedness,
            local: handedness,
        },
    )
}

/// Superhelix with independent centreline and local duplex handedness.
///
/// A paper-faithful nucleosome has positive local B-DNA twist but negative
/// superhelix torsion/pitch. Keeping these signs separate prevents the common
/// mistake of mirroring the local duplex merely to obtain a left-handed wrap.
pub fn superhelix_with_local_handedness(
    points: usize,
    turns: f64,
    radius: f64,
    pitch_per_turn: f64,
    local_radius: f64,
    local_bp_per_turn: f64,
    handedness: SuperhelixHandedness,
) -> Result<[Vec<V3>; 2], String> {
    if points < 2 {
        return Err("superhelix needs at least two samples".into());
    }
    if !turns.is_finite()
        || !radius.is_finite()
        || !pitch_per_turn.is_finite()
        || !local_radius.is_finite()
        || !local_bp_per_turn.is_finite()
        || !handedness.superhelix.is_finite()
        || !handedness.local.is_finite()
        || radius <= 0.0
        || local_radius <= 0.0
        || local_bp_per_turn <= 0.0
        || handedness.superhelix == 0.0
        || handedness.local == 0.0
    {
        return Err("invalid superhelix parameters".into());
    }
    let superhelix_sign = handedness.superhelix.signum();
    let local_sign = handedness.local.signum();
    // Keep residue progression around the centreline fixed; handedness is
    // the sign of axial pitch. Reversing both angle and pitch would merely
    // traverse the same geometric curve backwards and would not change its
    // writhe.
    let pitch_rate = superhelix_sign * pitch_per_turn / TAU;
    let arc_rate = (radius * radius + pitch_rate * pitch_rate).sqrt();
    let mut strands = [Vec::with_capacity(points), Vec::with_capacity(points)];
    for i in 0..points {
        let fraction = i as f64 / (points - 1) as f64;
        let phi = fraction * turns * TAU;
        let center = [radius * phi.cos(), radius * phi.sin(), pitch_rate * phi];
        let radial = [phi.cos(), phi.sin(), 0.0];
        let tangent = [
            -radius * phi.sin() / arc_rate,
            radius * phi.cos() / arc_rate,
            pitch_rate / arc_rate,
        ];
        let normal = normalize(cross(tangent, radial))
            .ok_or_else(|| "degenerate superhelix frame".to_owned())?;
        let local_phase = local_sign * i as f64 / local_bp_per_turn * TAU;
        for (strand_index, strand) in strands.iter_mut().enumerate() {
            let a = local_phase + strand_index as f64 * std::f64::consts::PI;
            let offset = [
                local_radius * (a.cos() * radial[0] + a.sin() * normal[0]),
                local_radius * (a.cos() * radial[1] + a.sin() * normal[1]),
                local_radius * (a.cos() * radial[2] + a.sin() * normal[2]),
            ];
            strand.push([
                center[0] + offset[0],
                center[1] + offset[1],
                center[2] + offset[2],
            ]);
        }
    }
    Ok(strands)
}

/// Nucleosome-like idealized wrap: 1.65 turns, 42 Å radius, 24 Å pitch.
pub fn wrapped_nucleosome_like(points: usize) -> Result<[Vec<V3>; 2], String> {
    superhelix_with_local_handedness(
        points,
        1.65,
        42.0,
        24.0,
        7.0,
        10.5,
        SuperhelixHandedness {
            superhelix: -1.0,
            local: 1.0,
        },
    )
}

fn rotate_y(point: V3, angle: f64) -> V3 {
    [
        angle.cos() * point[0] + angle.sin() * point[2],
        point[1],
        -angle.sin() * point[0] + angle.cos() * point[2],
    ]
}

/// Apply a smooth localized bend to a local duplex.
pub fn kinked_duplex(
    points: usize,
    bend_angle: f64,
    transition_start: f64,
    transition_end: f64,
) -> Result<[Vec<V3>; 2], String> {
    if !bend_angle.is_finite()
        || !transition_start.is_finite()
        || !transition_end.is_finite()
        || transition_start < 0.0
        || transition_end > 1.0
        || transition_start >= transition_end
    {
        return Err("invalid kink transition".into());
    }
    let mut strands = b_dna(points)?;
    for strand in &mut strands {
        for (i, point) in strand.iter_mut().enumerate() {
            let t = i as f64 / (points - 1) as f64;
            let u = ((t - transition_start) / (transition_end - transition_start)).clamp(0.0, 1.0);
            let smooth = u * u * (3.0 - 2.0 * u);
            *point = rotate_y(*point, bend_angle * smooth);
        }
    }
    Ok(strands)
}

/// Mirror a shape in the x=0 plane, reversing the geometric handedness.
pub fn mirror_x(strands: &[Vec<V3>; 2]) -> [Vec<V3>; 2] {
    std::array::from_fn(|strand_index| {
        strands[strand_index]
            .iter()
            .map(|p| [-p[0], p[1], p[2]])
            .collect()
    })
}

/// Reverse residue order on both strands without swapping strand identity.
pub fn reverse_both(strands: &[Vec<V3>; 2]) -> [Vec<V3>; 2] {
    std::array::from_fn(|strand_index| strands[strand_index].iter().rev().copied().collect())
}

/// Approximate centreline of a two-strand shape by pairwise midpoints.
pub fn centerline(strands: &[Vec<V3>; 2]) -> Result<Vec<V3>, String> {
    if strands[0].len() != strands[1].len() || strands[0].len() < 2 {
        return Err("strands must have equal length >= 2".into());
    }
    Ok(strands[0]
        .iter()
        .zip(&strands[1])
        .map(|(a, b)| {
            [
                0.5 * (a[0] + b[0]),
                0.5 * (a[1] + b[1]),
                0.5 * (a[2] + b[2]),
            ]
        })
        .collect())
}

/// Signed centreline pitch in turns per unit length.
///
/// The PCA axis is oriented along residue progression. A right-handed
/// transverse frame `(e1,e2,axis)` is then used to unwrap the centreline
/// azimuth; the regression slope of azimuth against axial height is the
/// signed superhelix pitch. This is an orientation diagnostic, not a writhe
/// estimator and is intentionally independent of the Gauss integral.
pub fn signed_axis_pitch(points: &[V3]) -> Result<f64, String> {
    if points.len() < 4 {
        return Err("signed pitch needs at least four centerline points".into());
    }
    let mut axis = pca_axis(points)?;
    let progression = sub(*points.last().unwrap(), points[0]);
    if dot(axis, progression) < 0.0 {
        axis = scale(axis, -1.0);
    }
    let centroid = points.iter().copied().fold([0.0; 3], add);
    let centroid = scale(centroid, 1.0 / points.len() as f64);
    let radial = points
        .iter()
        .map(|point| {
            let relative = sub(*point, centroid);
            sub(relative, scale(axis, dot(relative, axis)))
        })
        .max_by(|a, b| norm(*a).total_cmp(&norm(*b)))
        .ok_or("empty centerline")?;
    let e1 = normalize(radial).ok_or("degenerate transverse radius")?;
    let e2 = normalize(cross(axis, e1)).ok_or("degenerate transverse frame")?;
    let mut angles = Vec::with_capacity(points.len());
    for point in points {
        let relative = sub(*point, centroid);
        let transverse = sub(relative, scale(axis, dot(relative, axis)));
        let raw = dot(transverse, e2).atan2(dot(transverse, e1));
        let angle = if let Some(previous) = angles.last().copied() {
            let mut delta = raw - (previous % TAU);
            while delta > std::f64::consts::PI {
                delta -= TAU;
            }
            while delta < -std::f64::consts::PI {
                delta += TAU;
            }
            previous + delta
        } else {
            raw
        };
        angles.push(angle);
    }
    let heights: Vec<f64> = points
        .iter()
        .map(|point| dot(sub(*point, centroid), axis))
        .collect();
    let mean_height = heights.iter().sum::<f64>() / heights.len() as f64;
    let mean_angle = angles.iter().sum::<f64>() / angles.len() as f64;
    let mut numerator = 0.0;
    let mut denominator = 0.0;
    for (height, angle) in heights.iter().zip(&angles) {
        numerator += (height - mean_height) * (angle - mean_angle);
        denominator += (height - mean_height).powi(2);
    }
    if denominator <= 1e-12 {
        return Err("degenerate centerline height range".into());
    }
    Ok(numerator / denominator / TAU)
}

/// Estimate local duplex phase after removing centreline bending by discrete
/// parallel transport.  The radial vector from the pairwise centreline to
/// strand zero is measured in a frame transported along the centreline, so
/// the returned slope is a local-twist diagnostic rather than a PCA-frame
/// phase that can absorb superhelical axis rotation.
pub fn parallel_transport_phase_slope(strands: &[Vec<V3>; 2]) -> Result<f64, String> {
    if strands[0].len() != strands[1].len() || strands[0].len() < 4 {
        return Err(
            "parallel-transport phase needs equal strands with at least four points".into(),
        );
    }
    let centerline: Vec<V3> = strands[0]
        .iter()
        .zip(&strands[1])
        .map(|(a, b)| scale(add(*a, *b), 0.5))
        .collect();
    Ok(transported_phase(&strands[0], &centerline)?.0)
}

/// Rotation of a reference trace about an explicit centerline, measured in a
/// discretely parallel-transported frame.
///
/// Returns the median per-sample phase increment in turns (robust to
/// isolated kinks) and the full unwrapped phase series for linearity checks.
/// The centerline is the caller's physical choice: a pairwise midpoint for
/// duplexes, a smoothed trace for single-chain residual twist.
fn transported_phase(reference: &[V3], centerline: &[V3]) -> Result<(f64, Vec<f64>), String> {
    if reference.len() != centerline.len() || reference.len() < 4 {
        return Err("transported phase needs matched traces with at least four points".into());
    }
    let tangents = discrete_tangents(centerline)?;
    let mut normal = project_normal(sub(reference[0], centerline[0]), tangents[0])
        .or_else(|| transverse_frame_fallback(tangents[0]))
        .ok_or("transported phase has a degenerate initial radial vector")?;
    let mut phases = Vec::with_capacity(centerline.len());
    for index in 0..centerline.len() {
        if index > 0 {
            normal = transport_normal(normal, tangents[index - 1], tangents[index])
                .or_else(|| transverse_frame_fallback(tangents[index]))
                .ok_or("transported phase frame became degenerate")?;
        }
        let binormal = normalize(cross(tangents[index], normal))
            .ok_or("transported phase binormal became degenerate")?;
        let radial = sub(reference[index], centerline[index]);
        phases.push(dot(radial, binormal).atan2(dot(radial, normal)));
    }
    let unwrapped = unwrap_phase(&phases);
    let increments: Vec<f64> = unwrapped
        .windows(2)
        .map(|window| window[1] - window[0])
        .collect();
    let increment = median_value(&increments).ok_or("transported phase has no increments")?;
    Ok((increment / TAU, unwrapped))
}

/// Centered moving-average smoothing of an ordered trace.
///
/// The window must be odd and at least 3; it shrinks near the ends so the
/// output keeps the input length. Averaging over ~two helical turns removes
/// the local helix from the reference while following superhelical and loop
/// curvature, which vary over longer scales.
pub fn smooth_centerline(points: &[V3], window: usize) -> Result<Vec<V3>, String> {
    if window < 3 || window.is_multiple_of(2) {
        return Err("smoothing window must be odd and at least 3".into());
    }
    if points.len() < 4 {
        return Err("smoothing needs at least four ordered points".into());
    }
    let radius = window / 2;
    Ok((0..points.len())
        .map(|i| {
            let lo = i.saturating_sub(radius);
            let hi = (i + radius + 1).min(points.len());
            let mut sum = [0.0, 0.0, 0.0];
            for point in &points[lo..hi] {
                sum = add(sum, *point);
            }
            scale(sum, 1.0 / (hi - lo) as f64)
        })
        .collect())
}

/// Residual twist of a single ordered trace about its own smoothed axis.
///
/// This is the hierarchy-aware single-chain analogue of the pairwise
/// transported phase: the smoothed centerline absorbs superhelical and loop
/// curvature, so the residual rotation reports local helical winding even
/// when the trace is subordinated to a larger coil. Slope is in turns per
/// sample (residue); linearity is the R² of the unwrapped residual phase
/// against sample index. An alternating zig-zag residual (beta pleat) keeps
/// a near-zero regression slope with vanishing R² rather than aliasing into
/// a false turn count.
#[derive(Clone, Copy, Debug)]
pub struct ResidualTwist {
    pub slope_turns_per_residue: f64,
    pub linearity_r2: f64,
    pub helical_class: bool,
}

/// Minimum residual slope in turns per residue for the helical class.
pub const RESIDUAL_MIN_SLOPE: f64 = 0.15;
/// Minimum residual-phase linearity R² for the helical class.
pub const RESIDUAL_MIN_R2: f64 = 0.85;
/// Default smoothing window in residues (~two alpha-helical turns).
pub const RESIDUAL_SMOOTHING_WINDOW: usize = 7;
/// Default classification window in residues (~3.6 helical turns).
pub const RESIDUAL_WINDOW_LEN: usize = 13;

/// Residual twist of one sliding window over an ordered trace.
#[derive(Clone, Copy, Debug)]
pub struct ResidualWindow {
    pub start: usize,
    pub end: usize,
    pub twist: ResidualTwist,
}

/// Sliding-window residual twist (step one residue).
///
/// Windows shorter than the smoothing window or traces shorter than one
/// window fail closed. Each window is classified independently, so a mixed
/// chain reports its helical fraction instead of one chain-wide verdict.
pub fn residual_windows(
    trace: &[V3],
    window_len: usize,
    smoothing: usize,
) -> Result<Vec<ResidualWindow>, String> {
    if window_len < 9 {
        return Err("residual windows need at least nine residues".into());
    }
    if trace.len() < window_len {
        return Err("trace shorter than one residual window".into());
    }
    let mut out = Vec::with_capacity(trace.len() - window_len + 1);
    for start in 0..=trace.len() - window_len {
        let twist = residual_twist_phase(&trace[start..start + window_len], smoothing)?;
        out.push(ResidualWindow {
            start,
            end: start + window_len,
            twist,
        });
    }
    Ok(out)
}

pub fn residual_twist_phase(trace: &[V3], window: usize) -> Result<ResidualTwist, String> {
    let centerline = smooth_centerline(trace, window)?;
    let (slope_turns_per_residue, unwrapped) = transported_phase(trace, &centerline)?;
    let n = unwrapped.len() as f64;
    let mean_index = (n - 1.0) / 2.0;
    let mean_phase = unwrapped.iter().sum::<f64>() / n;
    let mut numerator = 0.0;
    let mut denominator = 0.0;
    let mut total = 0.0;
    for (index, phase) in unwrapped.iter().enumerate() {
        let di = index as f64 - mean_index;
        numerator += di * (phase - mean_phase);
        denominator += di * di;
        total += (phase - mean_phase).powi(2);
    }
    if denominator <= 1e-12 {
        return Err("degenerate residual phase index range".into());
    }
    let fit = numerator / denominator;
    let mut residual = 0.0;
    for (index, phase) in unwrapped.iter().enumerate() {
        let fitted = mean_phase + fit * (index as f64 - mean_index);
        residual += (phase - fitted).powi(2);
    }
    let linearity_r2 = if total <= 1e-18 {
        1.0
    } else {
        1.0 - residual / total
    };
    Ok(ResidualTwist {
        slope_turns_per_residue,
        linearity_r2,
        helical_class: slope_turns_per_residue.abs() >= RESIDUAL_MIN_SLOPE
            && linearity_r2 >= RESIDUAL_MIN_R2,
    })
}

fn discrete_tangents(points: &[V3]) -> Result<Vec<V3>, String> {
    let mut tangents = Vec::with_capacity(points.len());
    for index in 0..points.len() {
        let raw = if index == 0 {
            sub(points[1], points[0])
        } else if index + 1 == points.len() {
            sub(points[index], points[index - 1])
        } else {
            sub(points[index + 1], points[index - 1])
        };
        tangents.push(normalize(raw).ok_or("parallel-transport centerline has a zero tangent")?);
    }
    Ok(tangents)
}

fn project_normal(vector: V3, tangent: V3) -> Option<V3> {
    normalize(sub(vector, scale(tangent, dot(vector, tangent))))
}

fn transverse_frame_fallback(tangent: V3) -> Option<V3> {
    let (first, _) = transverse_frame(tangent).ok()?;
    Some(first)
}

fn transport_normal(normal: V3, previous_tangent: V3, tangent: V3) -> Option<V3> {
    let cosine = dot(previous_tangent, tangent).clamp(-1.0, 1.0);
    let rotation_axis = cross(previous_tangent, tangent);
    let sine = norm(rotation_axis);
    let transported = if sine < 1e-12 {
        if cosine >= 0.0 {
            normal
        } else {
            return None;
        }
    } else {
        let axis = scale(rotation_axis, 1.0 / sine);
        add(
            add(scale(normal, cosine), scale(cross(axis, normal), sine)),
            scale(axis, dot(axis, normal) * (1.0 - cosine)),
        )
    };
    project_normal(transported, tangent)
}

fn unwrap_phase(values: &[f64]) -> Vec<f64> {
    let mut unwrapped = values.to_vec();
    for index in 1..unwrapped.len() {
        while unwrapped[index] - unwrapped[index - 1] > std::f64::consts::PI {
            unwrapped[index] -= TAU;
        }
        while unwrapped[index] - unwrapped[index - 1] < -std::f64::consts::PI {
            unwrapped[index] += TAU;
        }
    }
    unwrapped
}

fn median_value(values: &[f64]) -> Option<f64> {
    if values.is_empty() || values.iter().any(|value| !value.is_finite()) {
        return None;
    }
    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);
    Some(sorted[sorted.len() / 2])
}

// ---------------------------------------------------------------------------
// Analytic polypeptide-backbone fixtures (geometry only).
//
// These constructors exercise the tube-section rasterizer on helical protein
// backbone geometry: a single alpha-helix trace and a two-chain coiled coil
// with independent superhelix/local handedness. They are mathematical
// fixtures, not deposited protein models: no side chains, no hydrogen bonds,
// no Ramachandran validation, and no sequence energetics. The DNA duplex
// layers (base pairing, nearest-neighbour thermodynamics, bp_per_turn twist
// reporting) do not transfer, so protein tests assert turn counts, section
// topology, and symmetry — never DNA twist units.
// ---------------------------------------------------------------------------

/// Parameters for a single analytic alpha-helix trace.
///
/// Defaults are canonical Cα geometry (3.6 residues/turn, 1.5 Å rise,
/// 2.3 Å radius). `handedness = +1.0` is the natural right-handed screw;
/// `-1.0` is its exact mirror. The values are fixture parameters, not a
/// claim that this curve reproduces any deposited backbone.
#[derive(Clone, Copy, Debug)]
pub struct AlphaHelixParams {
    /// Number of ordered trace samples (residue analogues).
    pub residues: usize,
    /// Axial rise per sample in Å.
    pub rise_per_residue: f64,
    /// Trace radius in Å.
    pub radius: f64,
    /// Samples per local turn.
    pub residues_per_turn: f64,
    /// +1 for a right-handed screw, -1 for its mirror.
    pub handedness: f64,
    /// Common phase offset in radians.
    pub phase: f64,
}

impl Default for AlphaHelixParams {
    fn default() -> Self {
        Self {
            residues: 37,
            rise_per_residue: 1.5,
            radius: 2.3,
            residues_per_turn: 3.6,
            handedness: 1.0,
            phase: 0.0,
        }
    }
}

/// Single analytic alpha-helix trace, ordered N-to-C analogue.
///
/// The curve is a graph over its axis (strictly increasing height), so every
/// transverse plane meets the tube exactly once: `K(h) = 1` is an analytic
/// contract, not a fitted observation.
pub fn alpha_helix(params: AlphaHelixParams) -> Result<Vec<V3>, String> {
    if params.residues < 2 {
        return Err("alpha helix needs at least two residues".into());
    }
    for (name, value) in [
        ("rise_per_residue", params.rise_per_residue),
        ("radius", params.radius),
        ("residues_per_turn", params.residues_per_turn),
        ("handedness", params.handedness),
        ("phase", params.phase),
    ] {
        if !value.is_finite() {
            return Err(format!("{name} must be finite"));
        }
    }
    if params.rise_per_residue <= 0.0 || params.radius <= 0.0 || params.residues_per_turn <= 0.0 {
        return Err("rise, radius, and residues_per_turn must be positive".into());
    }
    if params.handedness == 0.0 {
        return Err("handedness must be non-zero".into());
    }
    let sign = params.handedness.signum();
    Ok((0..params.residues)
        .map(|i| {
            let a = params.phase + sign * i as f64 / params.residues_per_turn * TAU;
            [
                params.radius * a.cos(),
                params.radius * a.sin(),
                i as f64 * params.rise_per_residue,
            ]
        })
        .collect())
}

/// Mirror a single ordered trace in the x=0 plane, reversing handedness.
pub fn mirror_trace(points: &[V3]) -> Vec<V3> {
    points.iter().map(|p| [-p[0], p[1], p[2]]).collect()
}

/// Parameters for an analytic extended beta-strand trace.
///
/// A minimal pleat proxy: uniform axial rise with an alternating transverse
/// offset. There is no sheet twist, no hydrogen bonding, and no side-chain
/// alternation; like `z_dna`'s zig-zag, it is the geometric null class
/// against which helical phase coherence is tested — not a deposited strand.
#[derive(Clone, Copy, Debug)]
pub struct BetaStrandParams {
    /// Number of ordered trace samples (residue analogues).
    pub residues: usize,
    /// Axial rise per sample in Å.
    pub rise_per_residue: f64,
    /// Alternating transverse pleat amplitude in Å.
    pub pleat: f64,
    /// Common transverse offset in Å.
    pub offset: f64,
}

impl Default for BetaStrandParams {
    fn default() -> Self {
        Self {
            residues: 25,
            rise_per_residue: 3.4,
            pleat: 0.7,
            offset: 0.0,
        }
    }
}

/// Single analytic extended beta-strand trace, ordered N-to-C analogue.
///
/// The curve is a graph over its axis with a periodic transverse zig-zag, so
/// transverse sections are elongated but non-rotating: thread-phase slope
/// near zero is the analytic contract.
pub fn beta_strand(params: BetaStrandParams) -> Result<Vec<V3>, String> {
    if params.residues < 2 {
        return Err("beta strand needs at least two residues".into());
    }
    for (name, value) in [
        ("rise_per_residue", params.rise_per_residue),
        ("pleat", params.pleat),
        ("offset", params.offset),
    ] {
        if !value.is_finite() {
            return Err(format!("{name} must be finite"));
        }
    }
    if params.rise_per_residue <= 0.0 || params.pleat < 0.0 {
        return Err("rise must be positive and pleat non-negative".into());
    }
    Ok((0..params.residues)
        .map(|i| {
            let side = if i % 2 == 0 { 1.0 } else { -1.0 };
            [
                params.offset + side * params.pleat,
                0.0,
                i as f64 * params.rise_per_residue,
            ]
        })
        .collect())
}

/// Parameters for an analytic two-chain coiled coil.
///
/// The natural combination is a left-handed superhelix
/// (`superhelix_handedness = -1.0`) of right-handed helices
/// (`local_handedness = +1.0`), kept as independent signs exactly as in
/// `superhelix_with_local_handedness`. The compressed default pitch exposes
/// multipass projection for the rasterizer; it is an analytic stress choice,
/// not a claim about natural coiled-coil superhelical pitch.
#[derive(Clone, Copy, Debug)]
pub struct CoiledCoilParams {
    /// Number of ordered samples per chain.
    pub residues: usize,
    /// Superhelix turn count over the fixture.
    pub superhelix_turns: f64,
    /// Superhelix radius in Å.
    pub superhelix_radius: f64,
    /// Axial advance per superhelix turn in Å.
    pub superhelix_pitch_per_turn: f64,
    /// +1/-1 superhelix handedness (natural coiled coils are -1).
    pub superhelix_handedness: f64,
    /// Local helix radius in Å.
    pub helix_radius: f64,
    /// Samples per local helical turn.
    pub residues_per_turn: f64,
    /// +1/-1 local helix handedness (natural alpha-helices are +1).
    pub local_handedness: f64,
    /// Angular offset of the second chain in radians (π for a dimer).
    pub chain_phase_offset: f64,
}

impl Default for CoiledCoilParams {
    fn default() -> Self {
        Self {
            residues: 64,
            superhelix_turns: 2.0,
            superhelix_radius: 5.0,
            superhelix_pitch_per_turn: 12.0,
            superhelix_handedness: -1.0,
            helix_radius: 2.3,
            residues_per_turn: 3.6,
            local_handedness: 1.0,
            chain_phase_offset: std::f64::consts::PI,
        }
    }
}

/// Two analytic alpha-helix chains wound on a common superhelix.
///
/// Local phase is measured by sample index, so the local helical class does
/// not silently change with the superhelix parameters. Residue progression
/// around the centreline is fixed; superhelix handedness is the sign of the
/// axial pitch, mirroring the convention in
/// `superhelix_with_local_handedness`.
pub fn coiled_coil(params: CoiledCoilParams) -> Result<[Vec<V3>; 2], String> {
    if params.residues < 2 {
        return Err("coiled coil needs at least two residues per chain".into());
    }
    for (name, value) in [
        ("superhelix_turns", params.superhelix_turns),
        ("superhelix_radius", params.superhelix_radius),
        (
            "superhelix_pitch_per_turn",
            params.superhelix_pitch_per_turn,
        ),
        ("superhelix_handedness", params.superhelix_handedness),
        ("helix_radius", params.helix_radius),
        ("residues_per_turn", params.residues_per_turn),
        ("local_handedness", params.local_handedness),
        ("chain_phase_offset", params.chain_phase_offset),
    ] {
        if !value.is_finite() {
            return Err(format!("{name} must be finite"));
        }
    }
    if params.superhelix_radius <= 0.0
        || params.helix_radius <= 0.0
        || params.residues_per_turn <= 0.0
    {
        return Err(
            "superhelix_radius, helix_radius, and residues_per_turn must be positive".into(),
        );
    }
    if params.superhelix_handedness == 0.0 || params.local_handedness == 0.0 {
        return Err("handedness values must be non-zero".into());
    }
    let superhelix_sign = params.superhelix_handedness.signum();
    let local_sign = params.local_handedness.signum();
    // Keep residue progression around the centreline fixed; handedness is
    // the sign of axial pitch. Reversing both angle and pitch would merely
    // traverse the same geometric curve backwards.
    let pitch_rate = superhelix_sign * params.superhelix_pitch_per_turn / TAU;
    let arc_rate =
        (params.superhelix_radius * params.superhelix_radius + pitch_rate * pitch_rate).sqrt();
    let mut chains = [
        Vec::with_capacity(params.residues),
        Vec::with_capacity(params.residues),
    ];
    for i in 0..params.residues {
        let fraction = i as f64 / (params.residues - 1) as f64;
        let phi = fraction * params.superhelix_turns * TAU;
        let center = [
            params.superhelix_radius * phi.cos(),
            params.superhelix_radius * phi.sin(),
            pitch_rate * phi,
        ];
        let radial = [phi.cos(), phi.sin(), 0.0];
        let tangent = [
            -params.superhelix_radius * phi.sin() / arc_rate,
            params.superhelix_radius * phi.cos() / arc_rate,
            pitch_rate / arc_rate,
        ];
        let normal = normalize(cross(tangent, radial))
            .ok_or_else(|| "degenerate coiled-coil frame".to_owned())?;
        let local_phase = local_sign * i as f64 / params.residues_per_turn * TAU;
        for (chain_index, chain) in chains.iter_mut().enumerate() {
            let a = local_phase + chain_index as f64 * params.chain_phase_offset;
            chain.push([
                center[0] + params.helix_radius * (a.cos() * radial[0] + a.sin() * normal[0]),
                center[1] + params.helix_radius * (a.cos() * radial[1] + a.sin() * normal[1]),
                center[2] + params.helix_radius * (a.cos() * radial[2] + a.sin() * normal[2]),
            ]);
        }
    }
    Ok(chains)
}

/// Maximum distance of either strand from its pairwise centerline.
pub fn max_half_separation(strands: &[Vec<V3>; 2]) -> Result<f64, String> {
    let axis = centerline(strands)?;
    Ok(strands[0]
        .iter()
        .zip(strands[1].iter())
        .zip(axis.iter())
        .map(|((a, b), _c)| 0.5 * norm([a[0] - b[0], a[1] - b[1], a[2] - b[2]]))
        .fold(0.0, f64::max))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn local_families_preserve_order_and_lengths() {
        for shape in [b_dna(32).unwrap(), a_dna(32).unwrap(), z_dna(32).unwrap()] {
            assert_eq!(shape[0].len(), 32);
            assert_eq!(shape[1].len(), 32);
            assert!(shape[0][31][2] > shape[0][0][2]);
        }
    }

    #[test]
    fn smoothing_rejects_bad_windows_and_short_traces() {
        let line: Vec<V3> = (0..8).map(|i| [0.0, 0.0, i as f64]).collect();
        assert!(smooth_centerline(&line, 4).is_err());
        assert!(smooth_centerline(&line, 2).is_err());
        assert!(smooth_centerline(&line[..3], 3).is_err());
        let smoothed = smooth_centerline(&line, 3).unwrap();
        assert_eq!(smoothed.len(), 8);
        for point in &smoothed {
            assert!(point[0].abs() < 1e-12 && point[1].abs() < 1e-12);
        }
    }

    #[test]
    fn residual_twist_recovers_helix_and_rejects_strand() {
        let helix = alpha_helix(AlphaHelixParams::default()).unwrap();
        let twist = residual_twist_phase(&helix, RESIDUAL_SMOOTHING_WINDOW).unwrap();
        assert!(
            (twist.slope_turns_per_residue - 1.0 / 3.6).abs() < 0.03,
            "slope={}",
            twist.slope_turns_per_residue
        );
        assert!(twist.linearity_r2 > 0.9, "r2={}", twist.linearity_r2);
        assert!(twist.helical_class);
        let mirrored = mirror_trace(&helix);
        let mirror_twist = residual_twist_phase(&mirrored, RESIDUAL_SMOOTHING_WINDOW).unwrap();
        assert!(
            (twist.slope_turns_per_residue + mirror_twist.slope_turns_per_residue).abs() < 0.03,
            "mirror must reverse residual slope"
        );
        assert!(mirror_twist.helical_class);
        let strand = beta_strand(BetaStrandParams::default()).unwrap();
        let flat = residual_twist_phase(&strand, RESIDUAL_SMOOTHING_WINDOW).unwrap();
        // The zig-zag residual alternates phase by ±π per step, so the median
        // increment aliases to half a turn; the regression linearity sees
        // through it (oscillation, not rotation) and the class stays false.
        assert!(flat.linearity_r2 < 0.5, "strand r2={}", flat.linearity_r2);
        assert!(!flat.helical_class);
    }

    #[test]
    fn mirror_and_reverse_are_exact_coordinate_operations() {
        let shape = b_dna(16).unwrap();
        let mirrored = mirror_x(&shape);
        assert_eq!(
            mirrored[0][3],
            [-shape[0][3][0], shape[0][3][1], shape[0][3][2]]
        );
        let reversed = reverse_both(&shape);
        assert_eq!(reversed[1][0], shape[1][15]);
    }

    #[test]
    fn superhelix_and_wrap_have_expected_lengths() {
        let shape = wrapped_nucleosome_like(65).unwrap();
        assert_eq!(shape[0].len(), 65);
        assert_eq!(shape[1].len(), 65);
        let axis = centerline(&shape).unwrap();
        assert_eq!(axis.len(), 65);
        assert!((max_half_separation(&shape).unwrap() - 7.0).abs() < 1e-9);
        assert!(axis[64][2] < axis[0][2]);
    }

    #[test]
    fn signed_pitch_distinguishes_superhelix_from_local_twist() {
        let positive = superhelix_with_local_handedness(
            65,
            1.5,
            18.0,
            16.0,
            7.0,
            10.5,
            SuperhelixHandedness {
                superhelix: 1.0,
                local: 1.0,
            },
        )
        .unwrap();
        let negative = superhelix_with_local_handedness(
            65,
            1.5,
            18.0,
            16.0,
            7.0,
            10.5,
            SuperhelixHandedness {
                superhelix: -1.0,
                local: 1.0,
            },
        )
        .unwrap();
        assert!(signed_axis_pitch(&centerline(&positive).unwrap()).unwrap() > 0.0);
        assert!(signed_axis_pitch(&centerline(&negative).unwrap()).unwrap() < 0.0);
    }

    #[test]
    fn parallel_transport_recovers_local_twist_and_mirror_sign() {
        let shape = superhelix_with_local_handedness(
            96,
            1.65,
            42.0,
            24.0,
            7.0,
            10.5,
            SuperhelixHandedness {
                superhelix: -1.0,
                local: 1.0,
            },
        )
        .unwrap();
        let mirrored = mirror_x(&shape);
        let slope = parallel_transport_phase_slope(&shape).unwrap();
        let mirrored_slope = parallel_transport_phase_slope(&mirrored).unwrap();
        assert!((slope - 1.0 / 10.5).abs() < 0.01, "slope={slope}");
        assert!((slope + mirrored_slope).abs() < 1e-10);
    }

    #[test]
    fn alpha_helix_preserves_order_and_canonical_parameters() {
        let helix = alpha_helix(AlphaHelixParams::default()).unwrap();
        assert_eq!(helix.len(), 37);
        for window in helix.windows(2) {
            assert!(window[1][2] > window[0][2]);
            assert!(((window[1][2] - window[0][2]) - 1.5).abs() < 1e-12);
        }
        for point in &helix {
            let radial = (point[0] * point[0] + point[1] * point[1]).sqrt();
            assert!((radial - 2.3).abs() < 1e-12);
        }
    }

    #[test]
    fn alpha_helix_rejects_degenerate_parameters() {
        assert!(
            alpha_helix(AlphaHelixParams {
                residues: 1,
                ..AlphaHelixParams::default()
            })
            .is_err()
        );
        assert!(
            alpha_helix(AlphaHelixParams {
                handedness: 0.0,
                ..AlphaHelixParams::default()
            })
            .is_err()
        );
        assert!(
            alpha_helix(AlphaHelixParams {
                radius: -2.3,
                ..AlphaHelixParams::default()
            })
            .is_err()
        );
    }

    #[test]
    fn mirror_trace_is_an_exact_coordinate_operation() {
        let helix = alpha_helix(AlphaHelixParams::default()).unwrap();
        let mirrored = mirror_trace(&helix);
        assert_eq!(mirrored.len(), helix.len());
        assert_eq!(mirrored[5], [-helix[5][0], helix[5][1], helix[5][2]]);
    }

    #[test]
    fn coiled_coil_chains_are_opposite_and_centered_on_superhelix() {
        let coil = coiled_coil(CoiledCoilParams::default()).unwrap();
        assert_eq!(coil[0].len(), 64);
        assert_eq!(coil[1].len(), 64);
        // Chain offset π puts the two chains on opposite sides of the frame.
        for (a, b) in coil[0].iter().zip(&coil[1]) {
            let separation =
                ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt();
            assert!((separation - 4.6).abs() < 1e-9, "separation={separation}");
        }
        // Pairwise midpoints recover the superhelix centreline exactly.
        let axis = centerline(&coil).unwrap();
        assert_eq!(axis.len(), 64);
        for (index, middle) in axis.iter().enumerate() {
            let fraction = index as f64 / 63.0 * 2.0 * TAU;
            let pitch_rate = -12.0 / TAU;
            assert!((middle[0] - 5.0 * fraction.cos()).abs() < 1e-9);
            assert!((middle[1] - 5.0 * fraction.sin()).abs() < 1e-9);
            assert!((middle[2] - pitch_rate * fraction).abs() < 1e-9);
        }
    }

    #[test]
    fn coiled_coil_rejects_degenerate_parameters() {
        assert!(
            coiled_coil(CoiledCoilParams {
                residues: 1,
                ..CoiledCoilParams::default()
            })
            .is_err()
        );
        assert!(
            coiled_coil(CoiledCoilParams {
                superhelix_handedness: 0.0,
                ..CoiledCoilParams::default()
            })
            .is_err()
        );
        assert!(
            coiled_coil(CoiledCoilParams {
                superhelix_radius: -5.0,
                ..CoiledCoilParams::default()
            })
            .is_err()
        );
    }

    #[test]
    fn kink_changes_terminal_direction_but_not_sample_count() {
        let straight = b_dna(64).unwrap();
        let kink = kinked_duplex(64, 0.9, 0.4, 0.6).unwrap();
        assert_eq!(kink[0].len(), straight[0].len());
        let straight_delta = [
            straight[0][63][0] - straight[0][0][0],
            straight[0][63][1] - straight[0][0][1],
            straight[0][63][2] - straight[0][0][2],
        ];
        let kink_delta = [
            kink[0][63][0] - kink[0][0][0],
            kink[0][63][1] - kink[0][0][1],
            kink[0][63][2] - kink[0][0][2],
        ];
        assert!(kink_delta[0].abs() > straight_delta[0].abs() + 1.0);
    }
}
