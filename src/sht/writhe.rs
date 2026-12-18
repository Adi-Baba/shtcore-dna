//! Differential Gauss writhe for ordered polygonal strands.
//!
//! This module is deliberately separate from the retired axis-centroid
//! winding proxy.  It computes the Gauss double integral directly on strand
//! edges, then subtracts a matched straight control so local duplex winding
//! cancels before the superhelical contribution is interpreted.

use crate::geom::vec3::{V3, add, cross, dot, norm, normalize, scale, sub};
use std::f64::consts::PI;

/// Numerical controls for the independent cross-checks.
#[derive(Clone, Copy, Debug)]
pub struct WritheSettings {
    /// Even number of composite-Simpson panels per edge pair.
    pub simpson_panels: usize,
}

impl Default for WritheSettings {
    fn default() -> Self {
        Self { simpson_panels: 64 }
    }
}

/// Edge-integral and Simpson results for one ordered strand.
#[derive(Clone, Copy, Debug)]
pub struct WritheEstimate {
    /// Polygonal edge-vector quadrature, in turns.
    pub edge_turns: f64,
    /// Composite-Simpson double quadrature, in turns.
    pub simpson_turns: f64,
    /// Absolute disagreement between the two estimators, in turns.
    pub abs_disagreement: f64,
    /// Near-singular segment pairs evaluated by the exact solid-angle
    /// fallback inside the Simpson cross-check.
    pub exact_fallback_pairs: usize,
}

/// Matched wrapped-minus-control result.
#[derive(Clone, Copy, Debug)]
pub struct DifferentialWrithe {
    pub wrapped: WritheEstimate,
    pub control: WritheEstimate,
    pub edge_delta_turns: f64,
    pub simpson_delta_turns: f64,
    pub abs_delta_disagreement: f64,
}

/// A caller-supplied physical bridge for two open curves with shared entry
/// and exit geometry. `bridge` contains only intermediate vertices, ordered
/// from the wrapped/control exit back to their shared entry. The closing edge
/// from the final bridge vertex to the first curve vertex is added by the
/// polygon routine. No bridge is inferred from a PCA axis or endpoint
/// distance.
#[derive(Clone, Debug)]
pub struct SharedClosureMap {
    pub bridge: Vec<V3>,
    /// Maximum allowed endpoint mismatch between the matched curves.
    pub endpoint_tolerance: f64,
    /// Minimum allowed tangent dot product between the matched curves.
    pub tangent_cosine_tolerance: f64,
}

impl Default for SharedClosureMap {
    fn default() -> Self {
        Self {
            bridge: Vec::new(),
            endpoint_tolerance: 1e-8,
            tangent_cosine_tolerance: 1e-8,
        }
    }
}

/// Summary of a deterministic closure-ensemble sensitivity run. The ensemble
/// is a declared prior over tangent-extension lengths; its mean is never an
/// estimate of closure-independent writhe.
#[derive(Clone, Debug, PartialEq)]
pub struct ClosureEnsembleEstimate {
    pub mean_turns: f64,
    pub lower_turns: f64,
    pub upper_turns: f64,
    pub minimum_turns: f64,
    pub maximum_turns: f64,
    pub samples: usize,
}

/// Declared prior and deterministic sampling controls for tangent closures.
#[derive(Clone, Copy, Debug)]
pub struct ClosureEnsembleSettings {
    pub samples: usize,
    pub seed: u64,
    pub extension_min: f64,
    pub extension_max: f64,
    pub confidence: f64,
}

impl Default for ClosureEnsembleSettings {
    fn default() -> Self {
        Self {
            samples: 256,
            seed: 20_261_118,
            extension_min: 20.0,
            extension_max: 80.0,
            confidence: 0.95,
        }
    }
}

/// Branch-unwrapped tangent-indicatrix differential along a declared
/// straight-control homotopy.
#[derive(Clone, Copy, Debug)]
pub struct IndicatrixHomotopy {
    /// Raw final indicatrix differential before adding its `2k` branch.
    pub raw_delta_turns: f64,
    /// Continuous value selected by starting at the matched control (`0`).
    pub continuous_delta_turns: f64,
    /// Integer branch selected by continuity; the physical shift is `2k`.
    pub final_branch_k: i32,
    /// Largest step-to-step change after branch unwrapping.
    pub max_step_jump_turns: f64,
}

/// Compute a differential writhe estimate for two residue-matched strands.
///
/// Both inputs must use the same ordered residue sampling.  The subtraction
/// is intentional: open-strand writhe contains a large local helical term,
/// while the matched straight control carries the same local term.
pub fn differential_writhe(
    wrapped: &[V3],
    control: &[V3],
    settings: WritheSettings,
) -> Result<DifferentialWrithe, String> {
    validate_chain(wrapped, "wrapped")?;
    validate_chain(control, "control")?;
    if wrapped.len() != control.len() {
        return Err("wrapped and control strands must have equal length".into());
    }
    let wrapped_estimate = estimate(wrapped, settings)?;
    let control_estimate = estimate(control, settings)?;
    let edge_delta_turns = wrapped_estimate.edge_turns - control_estimate.edge_turns;
    let simpson_delta_turns = wrapped_estimate.simpson_turns - control_estimate.simpson_turns;
    Ok(DifferentialWrithe {
        wrapped: wrapped_estimate,
        control: control_estimate,
        edge_delta_turns,
        simpson_delta_turns,
        abs_delta_disagreement: (edge_delta_turns - simpson_delta_turns).abs(),
    })
}

/// Compute relative closed-curve writhe after applying one supplied bridge to
/// two matched open curves. This is the production API for a physical
/// shared-endpoint/shared-tangent closure map: the curves must agree at both
/// endpoints and have the same oriented endpoint tangents, otherwise the
/// result is rejected rather than silently comparing different closures.
pub fn shared_closure_relative_writhe(
    wrapped: &[V3],
    control: &[V3],
    closure: &SharedClosureMap,
) -> Result<f64, String> {
    validate_chain(wrapped, "shared-closure wrapped")?;
    validate_chain(control, "shared-closure control")?;
    if wrapped.len() != control.len() {
        return Err("shared-closure chains must have equal length".into());
    }
    if !closure.endpoint_tolerance.is_finite() || closure.endpoint_tolerance <= 0.0 {
        return Err("shared-closure endpoint tolerance must be finite and positive".into());
    }
    if !(closure.tangent_cosine_tolerance.is_finite()
        && 0.0 <= closure.tangent_cosine_tolerance
        && closure.tangent_cosine_tolerance < 1.0)
    {
        return Err("shared-closure tangent tolerance must lie in [0,1)".into());
    }
    if norm(sub(wrapped[0], control[0])) > closure.endpoint_tolerance
        || norm(sub(wrapped[wrapped.len() - 1], control[control.len() - 1]))
            > closure.endpoint_tolerance
    {
        return Err("shared-closure endpoints do not match".into());
    }
    let wrapped_start = normalize(sub(wrapped[1], wrapped[0]))
        .ok_or_else(|| "shared-closure wrapped start tangent is degenerate".to_owned())?;
    let control_start = normalize(sub(control[1], control[0]))
        .ok_or_else(|| "shared-closure control start tangent is degenerate".to_owned())?;
    let end = wrapped.len() - 1;
    let wrapped_end = normalize(sub(wrapped[end], wrapped[end - 1]))
        .ok_or_else(|| "shared-closure wrapped end tangent is degenerate".to_owned())?;
    let control_end = normalize(sub(control[end], control[end - 1]))
        .ok_or_else(|| "shared-closure control end tangent is degenerate".to_owned())?;
    let tangent_limit = 1.0 - closure.tangent_cosine_tolerance;
    if dot(wrapped_start, control_start) < tangent_limit
        || dot(wrapped_end, control_end) < tangent_limit
    {
        return Err("shared-closure endpoint tangents do not match".into());
    }
    let mut wrapped_closed = wrapped.to_vec();
    wrapped_closed.extend(closure.bridge.iter().copied());
    let mut control_closed = control.to_vec();
    control_closed.extend(closure.bridge.iter().copied());
    let bridge_start = closure.bridge.first().copied().unwrap_or(wrapped[0]);
    let bridge_end = closure.bridge.last().copied().unwrap_or(wrapped[end]);
    if dot(
        normalize(sub(bridge_start, wrapped[end]))
            .ok_or_else(|| "shared-closure exit bridge is degenerate".to_owned())?,
        wrapped_end,
    ) < tangent_limit
        || dot(
            normalize(sub(wrapped[0], bridge_end))
                .ok_or_else(|| "shared-closure entry bridge is degenerate".to_owned())?,
            wrapped_start,
        ) < tangent_limit
    {
        return Err("shared-closure bridge does not match endpoint tangents".into());
    }
    let wrapped_value = closed_edge_vector_writhe(&wrapped_closed)?;
    let control_value = closed_edge_vector_writhe(&control_closed)?;
    Ok(wrapped_value - control_value)
}

/// Sample tangent-extension closures under an explicit uniform prior over
/// extension length. The returned interval describes closure sensitivity only;
/// it must not be reported as a closure-independent absolute writhe.
pub fn tangent_closure_ensemble_differential_writhe(
    wrapped: &[V3],
    control: &[V3],
    settings: ClosureEnsembleSettings,
) -> Result<ClosureEnsembleEstimate, String> {
    validate_chain(wrapped, "closure-ensemble wrapped")?;
    validate_chain(control, "closure-ensemble control")?;
    if wrapped.len() != control.len() {
        return Err("closure-ensemble chains must have equal length".into());
    }
    if settings.samples < 2 || settings.seed == 0 {
        return Err("closure ensemble needs at least two samples and a nonzero seed".into());
    }
    if !(settings.extension_min.is_finite()
        && settings.extension_max.is_finite()
        && 0.0 < settings.extension_min
        && settings.extension_min <= settings.extension_max)
    {
        return Err("closure extension prior must be finite, positive, and ordered".into());
    }
    if !(settings.confidence.is_finite() && 0.0 < settings.confidence && settings.confidence < 1.0)
    {
        return Err("closure ensemble confidence must lie strictly between zero and one".into());
    }
    let mut state = settings.seed;
    let mut values = Vec::with_capacity(settings.samples);
    for _ in 0..settings.samples {
        let unit = next_closure_uniform(&mut state);
        let extension =
            settings.extension_min + unit * (settings.extension_max - settings.extension_min);
        values.push(
            tangent_closed_edge_vector_writhe(wrapped, extension)?
                - tangent_closed_edge_vector_writhe(control, extension)?,
        );
    }
    values.sort_by(f64::total_cmp);
    let alpha = (1.0 - settings.confidence) / 2.0;
    Ok(ClosureEnsembleEstimate {
        mean_turns: values.iter().sum::<f64>() / values.len() as f64,
        lower_turns: closure_quantile(&values, alpha),
        upper_turns: closure_quantile(&values, 1.0 - alpha),
        minimum_turns: values[0],
        maximum_turns: values[values.len() - 1],
        samples: values.len(),
    })
}

fn next_closure_uniform(state: &mut u64) -> f64 {
    *state ^= *state >> 12;
    *state ^= *state << 25;
    *state ^= *state >> 27;
    let mixed = state.wrapping_mul(2_685_821_657_736_338_717);
    (mixed >> 11) as f64 / (1_u64 << 53) as f64
}

fn closure_quantile(sorted: &[f64], probability: f64) -> f64 {
    let position = probability.clamp(0.0, 1.0) * (sorted.len() - 1) as f64;
    let lower = position.floor() as usize;
    let upper = position.ceil() as usize;
    if lower == upper {
        sorted[lower]
    } else {
        sorted[lower] + (sorted[upper] - sorted[lower]) * (position - lower as f64)
    }
}

/// Compute both independent polygonal estimates for one strand.
pub fn estimate(points: &[V3], settings: WritheSettings) -> Result<WritheEstimate, String> {
    validate_chain(points, "strand")?;
    if settings.simpson_panels < 2 || !settings.simpson_panels.is_multiple_of(2) {
        return Err("simpson_panels must be even and at least two".into());
    }
    let edge_turns = edge_vector_writhe(points)?;
    let (simpson_turns, exact_fallback_pairs) =
        simpson_writhe_with_diagnostics(points, settings.simpson_panels)?;
    Ok(WritheEstimate {
        edge_turns,
        simpson_turns,
        abs_disagreement: (edge_turns - simpson_turns).abs(),
        exact_fallback_pairs,
    })
}

/// Gauss writhe using the polygonal edge-vector solid-angle formula.
///
/// Self and adjacent edge pairs contribute zero for a polygonal chain.  For
/// each non-adjacent pair, the Gauss map is a spherical quadrilateral formed
/// by the four endpoint-separation vectors.  The factor of two restores the
/// opposite `(i,j)` orientation after summing `i < j`.
pub fn edge_vector_writhe(points: &[V3]) -> Result<f64, String> {
    validate_chain(points, "strand")?;
    let mut total = 0.0;
    for i in 0..points.len() - 1 {
        for j in i + 2..points.len() - 1 {
            total += segment_solid_angle(points[i], points[i + 1], points[j], points[j + 1]);
        }
    }
    Ok(2.0 * total / (4.0 * PI))
}

/// Gauss writhe of a closed polygon formed by the supplied ordered vertices.
///
/// The closing edge is the final-to-first segment.  This is deliberately a
/// separate API from [`edge_vector_writhe`]: an open strand's endpoint
/// convention must never be silently changed by a caller that expects the
/// differential open-curve protocol.
pub fn closed_edge_vector_writhe(points: &[V3]) -> Result<f64, String> {
    validate_chain(points, "closed polygon")?;
    if norm(sub(points[0], points[points.len() - 1])) < 1e-12 {
        return Err("closed polygon must not repeat its first vertex".into());
    }
    let count = points.len();
    let mut total = 0.0;
    for i in 0..count {
        let i_next = (i + 1) % count;
        for j in i + 1..count {
            let j_next = (j + 1) % count;
            if j == i_next || (i == 0 && j_next == 0) {
                continue;
            }
            total += segment_solid_angle(points[i], points[i_next], points[j], points[j_next]);
        }
    }
    Ok(2.0 * total / (4.0 * PI))
}

/// Close an open strand by extending both endpoint tangents, then joining the
/// two distant extension points.  This is a sensitivity diagnostic only: the
/// extension length is an explicit caller parameter and must not be silently
/// selected as the biological convention.
pub fn tangent_closed_edge_vector_writhe(
    points: &[V3],
    extension_length: f64,
) -> Result<f64, String> {
    validate_chain(points, "tangent-closed strand")?;
    if !extension_length.is_finite() || extension_length <= 0.0 {
        return Err("extension_length must be finite and positive".into());
    }
    let start_tangent = normalize(sub(points[1], points[0]))
        .ok_or_else(|| "degenerate start tangent".to_owned())?;
    let end = points.len() - 1;
    let end_tangent = normalize(sub(points[end], points[end - 1]))
        .ok_or_else(|| "degenerate end tangent".to_owned())?;
    let start_extension = sub(points[0], scale(start_tangent, extension_length));
    let end_extension = add(points[end], scale(end_tangent, extension_length));
    let mut closed = Vec::with_capacity(points.len() + 2);
    closed.push(start_extension);
    closed.extend_from_slice(points);
    closed.push(end_extension);
    closed_edge_vector_writhe(&closed)
}

/// Close an open strand with a sampled cubic Hermite/Bézier bridge whose
/// endpoint derivatives match the strand tangents.  The bridge is appended
/// from the last residue back to the first; its handle length and sampling
/// count are explicit because they are physical-model choices, not numerical
/// defaults.  This is the smooth entry/exit closure diagnostic used to test
/// whether a one-segment tangent bridge is creating the observed sign.
pub fn hermite_closed_edge_vector_writhe(
    points: &[V3],
    handle_length: f64,
    bridge_segments: usize,
) -> Result<f64, String> {
    validate_chain(points, "Hermite-closed strand")?;
    if !handle_length.is_finite() || handle_length <= 0.0 {
        return Err("handle_length must be finite and positive".into());
    }
    if bridge_segments < 3 {
        return Err("bridge_segments must be at least three".into());
    }
    let start_tangent = normalize(sub(points[1], points[0]))
        .ok_or_else(|| "degenerate start tangent".to_owned())?;
    let end = points.len() - 1;
    let end_tangent = normalize(sub(points[end], points[end - 1]))
        .ok_or_else(|| "degenerate end tangent".to_owned())?;
    let p0 = points[end];
    let p1 = add(p0, scale(end_tangent, handle_length));
    let p3 = points[0];
    let p2 = sub(p3, scale(start_tangent, handle_length));
    let mut closed = points.to_vec();
    for index in 1..bridge_segments {
        let t = index as f64 / bridge_segments as f64;
        let omt = 1.0 - t;
        let b0 = omt * omt * omt;
        let b1 = 3.0 * omt * omt * t;
        let b2 = 3.0 * omt * t * t;
        let b3 = t * t * t;
        closed.push([
            b0 * p0[0] + b1 * p1[0] + b2 * p2[0] + b3 * p3[0],
            b0 * p0[1] + b1 * p1[1] + b2 * p2[1] + b3 * p3[1],
            b0 * p0[2] + b1 * p1[2] + b2 * p2[2] + b3 * p3[2],
        ]);
    }
    closed_edge_vector_writhe(&closed)
}

/// Close an ordered strand with the four-point planar axis construction used
/// for open chromatin trajectories: two points lie on an oriented axis above
/// and below the structure, and the other two are shifted in the plane spanned
/// by that axis and a declared entry/radial direction.  The axial margin and
/// lateral offset are explicit physical closure parameters.  This function
/// does not infer them or promote one choice to a production default.
pub fn planar_axis_closed_edge_vector_writhe(
    points: &[V3],
    axis: V3,
    entry_radial: V3,
    axial_margin: f64,
    lateral_offset: f64,
) -> Result<f64, String> {
    validate_chain(points, "planar-axis-closed strand")?;
    let axis = normalize(axis).ok_or_else(|| "degenerate closure axis".to_owned())?;
    if !axial_margin.is_finite() || axial_margin <= 0.0 {
        return Err("axial_margin must be finite and positive".into());
    }
    if !lateral_offset.is_finite() || lateral_offset <= 0.0 {
        return Err("lateral_offset must be finite and positive".into());
    }
    let origin = points.iter().copied().fold([0.0; 3], add);
    let origin = scale(origin, 1.0 / points.len() as f64);
    let radial_projection = sub(entry_radial, scale(axis, dot(entry_radial, axis)));
    let radial = normalize(radial_projection)
        .ok_or_else(|| "entry_radial must not be parallel to closure axis".to_owned())?;
    let axial_coordinates: Vec<f64> = points
        .iter()
        .map(|point| dot(sub(*point, origin), axis))
        .collect();
    let low = axial_coordinates
        .iter()
        .copied()
        .fold(f64::INFINITY, f64::min)
        - axial_margin;
    let high = axial_coordinates
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max)
        + axial_margin;
    let low_axis = add(origin, scale(axis, low));
    let high_axis = add(origin, scale(axis, high));
    let low_shifted = add(low_axis, scale(radial, lateral_offset));
    let high_shifted = add(high_axis, scale(radial, lateral_offset));
    let mut closed = points.to_vec();
    // Residue order is assumed to progress from low to high along the
    // supplied axis; the polygon then returns through the four planar points.
    closed.extend([high_shifted, high_axis, low_axis, low_shifted]);
    closed_edge_vector_writhe(&closed)
}

/// Fuller/Maggs-style open-curve writhe from the tangent indicatrix.
///
/// Segment tangents are joined by shortest great-circle arcs, including the
/// final-to-first geodesic that closes the open indicatrix.  The returned
/// signed spherical area is divided by `2π`.  This is intentionally a
/// separate estimator from spatial endpoint closure: it makes the endpoint
/// convention explicit on the unit sphere and is suitable for comparison
/// against the tangent-extension diagnostic.
pub fn tangent_indicatrix_writhe(points: &[V3]) -> Result<f64, String> {
    validate_chain(points, "tangent indicatrix")?;
    let tangents: Vec<V3> = points
        .windows(2)
        .map(|pair| {
            normalize(sub(pair[1], pair[0]))
                .ok_or_else(|| "degenerate tangent in indicatrix".to_owned())
        })
        .collect::<Result<_, _>>()?;
    let north = [0.0, 0.0, 1.0];
    let reference = if dot(north, tangents[0]).abs() > 0.999_999 {
        [1.0, 0.0, 0.0]
    } else {
        north
    };
    tangent_indicatrix_area(&tangents, reference)
}

/// Tangent-indicatrix writhe using an explicitly supplied fixed point `C` on
/// the unit sphere.  Choosing `C` as a transported fibre/axis direction is
/// the stable convention used in chromatin writhe derivations; callers must
/// orient it independently rather than inheriting a PCA sign.
pub fn tangent_indicatrix_writhe_with_reference(
    points: &[V3],
    reference: V3,
) -> Result<f64, String> {
    validate_chain(points, "tangent indicatrix")?;
    let tangents: Vec<V3> = points
        .windows(2)
        .map(|pair| {
            normalize(sub(pair[1], pair[0]))
                .ok_or_else(|| "degenerate tangent in indicatrix".to_owned())
        })
        .collect::<Result<_, _>>()?;
    if tangents.len() < 3 {
        return Err("tangent indicatrix needs at least three tangents".into());
    }
    tangent_indicatrix_area(&tangents, reference)
}

/// Differential writhe from a closed tangent-indicatrix loop.
///
/// The wrapped and control chains are traversed with their deposited residue
/// ordering.  Their tangent paths are joined at the exit and entry by the
/// shortest spherical geodesics, then the control path is traversed backwards.
/// This makes the closure convention explicit and does not require an
/// arbitrary fixed point on the sphere.  The result is a relative open-curve
/// writhe diagnostic; it is not silently promoted to the polygonal Gauss
/// estimator used by the production runner.
pub fn geodesic_differential_writhe(
    wrapped: &[V3],
    control: &[V3],
    geodesic_subdivisions: usize,
) -> Result<f64, String> {
    validate_chain(wrapped, "geodesic differential wrapped")?;
    validate_chain(control, "geodesic differential control")?;
    if geodesic_subdivisions == 0 {
        return Err("geodesic closure needs at least one subdivision".into());
    }
    let wrapped_tangents = chain_tangents(wrapped, "wrapped")?;
    let control_tangents = chain_tangents(control, "control")?;
    let mut polygon = Vec::with_capacity(
        wrapped_tangents.len() + control_tangents.len() + 2 * geodesic_subdivisions,
    );
    polygon.extend(wrapped_tangents.iter().copied());
    append_spherical_geodesic(
        &mut polygon,
        *wrapped_tangents.last().unwrap(),
        *control_tangents.last().unwrap(),
        geodesic_subdivisions,
    )?;
    polygon.push(*control_tangents.last().unwrap());
    polygon.extend(control_tangents.iter().rev().copied().skip(1));
    append_spherical_geodesic(
        &mut polygon,
        control_tangents[0],
        wrapped_tangents[0],
        geodesic_subdivisions,
    )?;
    spherical_polygon_area(&polygon)
}

/// Evaluate the endpoint-conditioned differential on overlapping matched
/// windows.  Each window is closed independently by the same shortest
/// geodesics as [`geodesic_differential_writhe`]; no local value is scaled to
/// the full chain and no integer branch is reselected.  This is a
/// structure-preserving window diagnostic for uncertainty, not a replacement
/// for the full-chain estimand.
pub fn geodesic_differential_window_deltas(
    wrapped: &[V3],
    control: &[V3],
    window_fraction: f64,
    geodesic_subdivisions: usize,
) -> Result<Vec<f64>, String> {
    validate_chain(wrapped, "geodesic window wrapped")?;
    validate_chain(control, "geodesic window control")?;
    if wrapped.len() != control.len() {
        return Err("geodesic window chains must have equal length".into());
    }
    if !(window_fraction.is_finite() && 0.0 < window_fraction && window_fraction <= 1.0) {
        return Err("geodesic window fraction must be finite and in (0, 1]".into());
    }
    let point_count = wrapped.len();
    let window = ((point_count as f64 * window_fraction).round() as usize).clamp(4, point_count);
    let step = (window / 2).max(1);
    let mut values = Vec::new();
    let mut start = 0;
    while start + window <= point_count {
        values.push(geodesic_differential_writhe(
            &wrapped[start..start + window],
            &control[start..start + window],
            geodesic_subdivisions,
        )?);
        start += step;
    }
    if values.is_empty() {
        values.push(geodesic_differential_writhe(
            wrapped,
            control,
            geodesic_subdivisions,
        )?);
    }
    Ok(values)
}

fn append_spherical_geodesic(
    polygon: &mut Vec<V3>,
    start: V3,
    end: V3,
    subdivisions: usize,
) -> Result<(), String> {
    let start = normalize(start).ok_or("geodesic closure has a degenerate start tangent")?;
    let end = normalize(end).ok_or("geodesic closure has a degenerate end tangent")?;
    let cosine = dot(start, end).clamp(-1.0, 1.0);
    let angle = cosine.acos();
    if angle < 1e-12 {
        return Ok(());
    }
    let mut orthogonal = sub(end, scale(start, cosine));
    if norm(orthogonal) < 1e-10 {
        let candidate = if start[0].abs() < start[1].abs() {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        orthogonal = cross(start, candidate);
    }
    let orthogonal = normalize(orthogonal).ok_or("geodesic closure has no transverse direction")?;
    for step in 1..=subdivisions {
        let fraction = step as f64 / subdivisions as f64;
        let point = add(
            scale(start, (angle * fraction).cos()),
            scale(orthogonal, (angle * fraction).sin()),
        );
        if step < subdivisions {
            polygon.push(point);
        }
    }
    Ok(())
}

fn spherical_polygon_area(polygon: &[V3]) -> Result<f64, String> {
    if polygon.len() < 3 {
        return Err("geodesic differential needs a spherical polygon".into());
    }
    let anchor = normalize(polygon[0]).ok_or("spherical polygon anchor is degenerate")?;
    let mut area = 0.0;
    for pair in polygon[1..].windows(2) {
        area += spherical_triangle_area(anchor, pair[0], pair[1]);
    }
    // The fan triangulation includes the final polygon edge back to the
    // anchor, so no fixed reference point or branch heuristic is needed.
    Ok(area / (2.0 * PI))
}

/// Resolve the tangent-indicatrix modulo branch by continuity from a matched
/// straight control. The interpolation is explicit and reproducible; no
/// expected biological sign is used to select the branch.
pub fn indicatrix_homotopy(
    wrapped: &[V3],
    control: &[V3],
    reference: V3,
    steps: usize,
) -> Result<IndicatrixHomotopy, String> {
    validate_chain(wrapped, "indicatrix homotopy wrapped")?;
    validate_chain(control, "indicatrix homotopy control")?;
    if wrapped.len() != control.len() {
        return Err("indicatrix homotopy chains must have equal length".into());
    }
    if steps == 0 {
        return Err("indicatrix homotopy needs at least one step".into());
    }
    let fractions: Vec<f64> = (0..=steps).map(|step| step as f64 / steps as f64).collect();
    indicatrix_homotopy_schedule(wrapped, control, reference, &fractions)
}

/// Branch-unwrapped indicatrix differential over an explicit monotone
/// homotopy schedule. The schedule must start at 0 (the matched control) and
/// end at 1 (the wrapped coordinates); nonlinear schedules are useful for
/// checking that branch selection is not a linear-path artifact.
pub fn indicatrix_homotopy_schedule(
    wrapped: &[V3],
    control: &[V3],
    reference: V3,
    fractions: &[f64],
) -> Result<IndicatrixHomotopy, String> {
    validate_chain(wrapped, "indicatrix homotopy wrapped")?;
    validate_chain(control, "indicatrix homotopy control")?;
    if wrapped.len() != control.len() {
        return Err("indicatrix homotopy chains must have equal length".into());
    }
    let control_value = tangent_indicatrix_writhe_with_reference(control, reference)?;
    if fractions.len() < 2 {
        return Err("indicatrix homotopy schedule needs at least two fractions".into());
    }
    if fractions[0].abs() > 1e-12
        || (fractions[fractions.len() - 1] - 1.0).abs() > 1e-12
        || fractions.iter().any(|fraction| !fraction.is_finite())
        || fractions.windows(2).any(|pair| pair[1] < pair[0])
    {
        return Err("indicatrix homotopy schedule must be finite, monotone, and span 0..1".into());
    }
    let mut previous = 0.0;
    let mut final_branch = 0;
    let mut max_step_jump: f64 = 0.0;
    let mut raw_final = 0.0;
    for (step, fraction) in fractions.iter().copied().enumerate() {
        let interpolated: Vec<V3> = wrapped
            .iter()
            .zip(control)
            .map(|(w, c)| {
                [
                    c[0] + fraction * (w[0] - c[0]),
                    c[1] + fraction * (w[1] - c[1]),
                    c[2] + fraction * (w[2] - c[2]),
                ]
            })
            .collect();
        let raw =
            tangent_indicatrix_writhe_with_reference(&interpolated, reference)? - control_value;
        if step + 1 == fractions.len() {
            raw_final = raw;
        }
        let mut best = (raw, 0_i32, (raw - previous).abs());
        for branch in -16_i32..=16_i32 {
            let candidate = raw + 2.0 * branch as f64;
            let jump = (candidate - previous).abs();
            if jump < best.2 {
                best = (candidate, branch, jump);
            }
        }
        if step > 0 {
            max_step_jump = max_step_jump.max(best.2);
        }
        previous = best.0;
        final_branch = best.1;
    }
    Ok(IndicatrixHomotopy {
        raw_delta_turns: raw_final,
        continuous_delta_turns: previous,
        final_branch_k: final_branch,
        max_step_jump_turns: max_step_jump,
    })
}

/// Build branch-preserving residue-edge estimates for the homotopy result.
///
/// The integer branch is selected once on the full matched chains.  The
/// spherical-area differential is then decomposed into local tangent-edge
/// terms; the global geodesic closure term is distributed uniformly across
/// those terms before each residue-edge contribution is rescaled to the full
/// length.
/// This keeps every bootstrap replicate on the same full-structure branch,
/// unlike independently rerunning a homotopy on truncated open curves.
pub fn indicatrix_homotopy_residue_deltas(
    wrapped: &[V3],
    control: &[V3],
    reference: V3,
    steps: usize,
) -> Result<Vec<f64>, String> {
    let (terms, branch_k) = homotopy_residue_terms(wrapped, control, reference, steps)?;
    let tangent_count = terms.len();
    Ok(terms
        .into_iter()
        .map(|term| term * tangent_count as f64 + 2.0 * branch_k as f64)
        .collect())
}

/// Build contiguous, topology-preserving block estimates for the homotopy
/// differential.  The branch and endpoint closure are selected once on the
/// complete matched chains.  Each overlapping block then scales its local
/// spherical-area sum to the full tangent count, so block resampling does not
/// pretend that adjacent residue edges are independent observations.
///
/// This is an uncertainty diagnostic, not a new branch-selection rule.  A
/// caller must report the requested block fraction because changing it changes
/// the estimand's sampling variance.
pub fn indicatrix_homotopy_block_deltas(
    wrapped: &[V3],
    control: &[V3],
    reference: V3,
    steps: usize,
    block_fraction: f64,
) -> Result<Vec<f64>, String> {
    let (terms, branch_k) = homotopy_residue_terms(wrapped, control, reference, steps)?;
    if !(block_fraction.is_finite() && 0.0 < block_fraction && block_fraction <= 1.0) {
        return Err("homotopy block fraction must be finite and in (0, 1]".into());
    }
    let tangent_count = terms.len();
    let block = ((tangent_count as f64 * block_fraction).round() as usize).clamp(2, tangent_count);
    let step = (block / 2).max(1);
    let mut values = Vec::new();
    let mut start = 0;
    while start + block <= tangent_count {
        let local_sum: f64 = terms[start..start + block].iter().sum();
        values.push(local_sum * tangent_count as f64 / block as f64 + 2.0 * branch_k as f64);
        start += step;
    }
    if values.is_empty() {
        let local_sum: f64 = terms.iter().sum();
        values.push(local_sum + 2.0 * branch_k as f64);
    }
    // Overlapping windows do not tile the chain exactly.  Recenter their
    // estimates on the declared full-chain point estimate so the uncertainty
    // interval changes only the sampling model, never the estimand itself.
    let full_value: f64 = terms.iter().sum::<f64>() + 2.0 * branch_k as f64;
    let block_mean = values.iter().sum::<f64>() / values.len() as f64;
    for value in &mut values {
        *value += full_value - block_mean;
    }
    Ok(values)
}

fn homotopy_residue_terms(
    wrapped: &[V3],
    control: &[V3],
    reference: V3,
    steps: usize,
) -> Result<(Vec<f64>, i32), String> {
    validate_chain(wrapped, "indicatrix homotopy wrapped")?;
    validate_chain(control, "indicatrix homotopy control")?;
    if wrapped.len() != control.len() {
        return Err("indicatrix homotopy chains must have equal length".into());
    }
    if wrapped.len() < 5 {
        return Err("homotopy residues need at least five matched residues".into());
    }
    let homotopy = indicatrix_homotopy(wrapped, control, reference, steps)?;
    let reference =
        normalize(reference).ok_or_else(|| "indicatrix reference is degenerate".to_owned())?;
    let wrapped_tangents = chain_tangents(wrapped, "wrapped")?;
    let control_tangents = chain_tangents(control, "control")?;
    let tangent_count = wrapped_tangents.len();
    let closure_delta = spherical_triangle_area(
        reference,
        *wrapped_tangents.last().unwrap(),
        wrapped_tangents[0],
    ) - spherical_triangle_area(
        reference,
        *control_tangents.last().unwrap(),
        control_tangents[0],
    );
    let local_count = tangent_count - 1;
    let closure_share = closure_delta / tangent_count as f64;
    let mut terms = Vec::with_capacity(tangent_count);
    for index in 0..local_count {
        let local_delta = spherical_triangle_area(
            reference,
            wrapped_tangents[index],
            wrapped_tangents[index + 1],
        ) - spherical_triangle_area(
            reference,
            control_tangents[index],
            control_tangents[index + 1],
        );
        terms.push((local_delta + closure_share) / (2.0 * PI));
    }
    terms.push(closure_share / (2.0 * PI));
    Ok((terms, homotopy.final_branch_k))
}

fn chain_tangents(points: &[V3], label: &str) -> Result<Vec<V3>, String> {
    points
        .windows(2)
        .map(|pair| {
            normalize(sub(pair[1], pair[0]))
                .ok_or_else(|| format!("degenerate {label} tangent in indicatrix"))
        })
        .collect()
}

fn tangent_indicatrix_area(tangents: &[V3], reference: V3) -> Result<f64, String> {
    let reference =
        normalize(reference).ok_or_else(|| "indicatrix reference is degenerate".to_owned())?;
    let mut area = 0.0;
    for pair in tangents.windows(2) {
        area += spherical_triangle_area(reference, pair[0], pair[1]);
    }
    // The final-to-first edge is the prescribed geodesic closure.
    area += spherical_triangle_area(reference, *tangents.last().unwrap(), tangents[0]);
    Ok(area / (2.0 * PI))
}

fn spherical_triangle_area(a: V3, b: V3, c: V3) -> f64 {
    let numerator = dot(a, cross(b, c));
    let denominator = 1.0 + dot(a, b) + dot(b, c) + dot(c, a);
    2.0 * numerator.atan2(denominator)
}

/// Gauss writhe using composite Simpson quadrature on each non-adjacent edge
/// pair.  This is intentionally independent of the edge-vector quadrature.
pub fn simpson_writhe(points: &[V3], panels: usize) -> Result<f64, String> {
    Ok(simpson_writhe_with_diagnostics(points, panels)?.0)
}

fn simpson_writhe_with_diagnostics(points: &[V3], panels: usize) -> Result<(f64, usize), String> {
    validate_chain(points, "strand")?;
    if panels < 2 || !panels.is_multiple_of(2) {
        return Err("simpson panels must be even and at least two".into());
    }
    let mut integral = 0.0;
    let mut exact_fallback_pairs = 0;
    for i in 0..points.len() - 1 {
        let a = points[i];
        let e = sub(points[i + 1], a);
        for j in i + 2..points.len() - 1 {
            let c = points[j];
            let f = sub(points[j + 1], c);
            let distance = segment_distance(a, points[i + 1], c, points[j + 1]);
            if distance < 1.0 {
                // Near-singular pairs are evaluated by the exact spherical
                // quadrilateral formula.  Plain tensor Simpson samples can
                // land on opposite sides of the sharp Gauss-map peak and
                // produce a false branch-sized error.
                integral += segment_solid_angle(a, points[i + 1], c, points[j + 1]);
                exact_fallback_pairs += 1;
                continue;
            }
            // Composite Simpson needs finer panels for near, non-adjacent
            // edges.  Without this distance-aware refinement the sharply
            // peaked Gauss kernel aliases into enormous, non-converged values
            // on wrapped nucleosome coordinates.
            let pair_panels = refined_panels(panels, distance, norm(e).max(norm(f)));
            integral += simpson_pair(a, e, c, f, pair_panels);
        }
    }
    Ok((integral / (2.0 * PI), exact_fallback_pairs))
}

fn simpson_pair(a: V3, e: V3, c: V3, f: V3, panels: usize) -> f64 {
    let h = 1.0 / panels as f64;
    let mut pair = 0.0;
    for m in 0..=panels {
        let u = m as f64 * h;
        let wm = simpson_weight(m, panels);
        let r = [a[0] + u * e[0], a[1] + u * e[1], a[2] + u * e[2]];
        for n in 0..=panels {
            let v = n as f64 * h;
            let wn = simpson_weight(n, panels);
            let s = [c[0] + v * f[0], c[1] + v * f[1], c[2] + v * f[2]];
            pair += wm * wn * gauss_kernel(r, s, e, f);
        }
    }
    pair * h * h / 9.0
}

fn refined_panels(base: usize, distance: f64, edge_length: f64) -> usize {
    if !distance.is_finite() || distance <= 1e-9 {
        return 256;
    }
    let scale = (edge_length / distance).sqrt().max(1.0);
    let requested = (base as f64 * scale).ceil() as usize;
    requested.clamp(base, 256).next_multiple_of(2)
}

/// Minimum distance between two closed line segments.
fn segment_distance(a: V3, b: V3, c: V3, d: V3) -> f64 {
    let u = sub(b, a);
    let v = sub(d, c);
    let w = sub(a, c);
    let aa = dot(u, u);
    let bb = dot(u, v);
    let cc = dot(v, v);
    let dd = dot(u, w);
    let ee = dot(v, w);
    let denominator = aa * cc - bb * bb;
    let (mut sn, mut sd, mut tn, mut td) = if denominator < 1e-14 {
        (0.0, 1.0, ee, cc.max(1e-14))
    } else {
        (
            bb * ee - cc * dd,
            denominator,
            aa * ee - bb * dd,
            denominator,
        )
    };
    if sn < 0.0 {
        sn = 0.0;
        tn = ee;
        td = cc.max(1e-14);
    } else if sn > sd {
        sn = sd;
        tn = ee + bb;
        td = cc.max(1e-14);
    }
    if tn < 0.0 {
        tn = 0.0;
        if -dd < 0.0 {
            sn = 0.0;
        } else if -dd > aa {
            sn = sd;
        } else {
            sn = -dd;
            sd = aa;
        }
    } else if tn > td {
        tn = td;
        if -dd + bb < 0.0 {
            sn = 0.0;
        } else if -dd + bb > aa {
            sn = sd;
        } else {
            sn = -dd + bb;
            sd = aa;
        }
    }
    let sc = if sn.abs() < 1e-14 { 0.0 } else { sn / sd };
    let tc = if tn.abs() < 1e-14 { 0.0 } else { tn / td };
    norm(sub(add(a, scale(u, sc)), add(c, scale(v, tc))))
}

fn validate_chain(points: &[V3], label: &str) -> Result<(), String> {
    if points.len() < 4 {
        return Err(format!("{label} needs at least four ordered points"));
    }
    for (index, point) in points.iter().enumerate() {
        if point.iter().any(|value| !value.is_finite()) {
            return Err(format!("{label} point {index} is non-finite"));
        }
        if index > 0 && norm(sub(*point, points[index - 1])) < 1e-12 {
            return Err(format!("{label} has a zero-length edge at {index}"));
        }
    }
    Ok(())
}

fn gauss_kernel(r: V3, s: V3, edge: V3, other_edge: V3) -> f64 {
    let separation = sub(r, s);
    let denominator = norm(separation).powi(3);
    if denominator < 1e-24 {
        0.0
    } else {
        dot(separation, cross(edge, other_edge)) / denominator
    }
}

fn segment_solid_angle(p1: V3, p2: V3, p3: V3, p4: V3) -> f64 {
    let r13 = sub(p3, p1);
    let r14 = sub(p4, p1);
    let r24 = sub(p4, p2);
    let r23 = sub(p3, p2);
    let normals = [
        cross(r13, r14),
        cross(r14, r24),
        cross(r24, r23),
        cross(r23, r13),
    ];
    let mut unit = [[0.0; 3]; 4];
    for (slot, normal) in unit.iter_mut().zip(normals) {
        let length = norm(normal);
        if !length.is_finite() || length < 1e-14 {
            return 0.0;
        }
        *slot = scale(normal, 1.0 / length);
    }
    let omega = unit
        .iter()
        .zip(unit.iter().cycle().skip(1))
        .take(4)
        .map(|(a, b)| dot(*a, *b).clamp(-1.0, 1.0).asin())
        .sum::<f64>();
    let sign = dot(cross(sub(p4, p3), sub(p2, p1)), r13).signum();
    omega * sign
}

fn simpson_weight(index: usize, panels: usize) -> f64 {
    if index == 0 || index == panels {
        1.0
    } else if index.is_multiple_of(2) {
        2.0
    } else {
        4.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::vec3::scale;
    const TAU: f64 = 2.0 * PI;

    /// Parametric helix used to anchor the coordinate convention.  Increasing
    /// `t` rotates counter-clockwise when viewed from +z and advances toward
    /// +z; this is the explicit right-handed reference for this crate.
    fn signed_helix(turns: f64, samples: usize, mirror: bool) -> Vec<V3> {
        (0..samples)
            .map(|i| {
                let t = i as f64 * turns * TAU / (samples - 1) as f64;
                let x = t.cos();
                let y = t.sin();
                if mirror {
                    [-x, y, 0.15 * t]
                } else {
                    [x, y, 0.15 * t]
                }
            })
            .collect()
    }

    /// A multi-turn superhelix/plectoneme-like reference.  The small periodic
    /// axial modulation preserves the positive screw orientation while making
    /// this fixture distinct from the uniform helix.
    fn signed_superhelix(turns: f64, samples: usize, mirror: bool) -> Vec<V3> {
        (0..samples)
            .map(|i| {
                let t = i as f64 * turns * TAU / (samples - 1) as f64;
                let x = 4.0 * t.cos();
                let y = 4.0 * t.sin();
                let z = 0.8 * t + 0.35 * (2.0 * t).sin();
                if mirror { [-x, y, z] } else { [x, y, z] }
            })
            .collect()
    }

    #[test]
    fn planar_circle_has_zero_writhe() {
        let points: Vec<V3> = (0..48)
            .map(|i| {
                let t = 2.0 * PI * i as f64 / 47.0;
                [t.cos(), t.sin(), 0.0]
            })
            .collect();
        let estimate = estimate(&points, WritheSettings::default()).unwrap();
        assert!(
            estimate.edge_turns.abs() < 1e-6,
            "edge={}",
            estimate.edge_turns
        );
        assert!(
            estimate.simpson_turns.abs() < 1e-6,
            "simpson={}",
            estimate.simpson_turns
        );
    }

    #[test]
    fn mirror_antisymmetry_is_exact_to_quadrature() {
        let right = estimate(&signed_helix(2.25, 65, false), WritheSettings::default()).unwrap();
        let left = estimate(&signed_helix(2.25, 65, true), WritheSettings::default()).unwrap();
        assert!((right.edge_turns + left.edge_turns).abs() < 1e-8);
        assert!((right.simpson_turns + left.simpson_turns).abs() < 1e-8);
    }

    #[test]
    fn signed_helix_fixture_anchors_right_handed_positive_convention() {
        let settings = WritheSettings { simpson_panels: 32 };
        let right = estimate(&signed_helix(2.25, 65, false), settings).unwrap();
        let left = estimate(&signed_helix(2.25, 65, true), settings).unwrap();
        assert!(
            right.edge_turns > 0.1,
            "right-handed edge={}",
            right.edge_turns
        );
        assert!(
            right.simpson_turns > 0.1,
            "right-handed Simpson={}",
            right.simpson_turns
        );
        assert!(
            left.edge_turns < -0.1,
            "left-handed edge={}",
            left.edge_turns
        );
        assert!(
            left.simpson_turns < -0.1,
            "left-handed Simpson={}",
            left.simpson_turns
        );
        assert!(
            right.abs_disagreement < 2e-5,
            "right disagreement={}",
            right.abs_disagreement
        );
        assert!(
            left.abs_disagreement < 2e-5,
            "left disagreement={}",
            left.abs_disagreement
        );
    }

    #[test]
    fn signed_superhelix_fixture_preserves_sign_under_mirror() {
        let settings = WritheSettings { simpson_panels: 24 };
        let right = estimate(&signed_superhelix(2.5, 49, false), settings).unwrap();
        let left = estimate(&signed_superhelix(2.5, 49, true), settings).unwrap();
        assert!(
            right.edge_turns > 0.1,
            "superhelix edge={}",
            right.edge_turns
        );
        assert!(
            right.simpson_turns > 0.1,
            "superhelix Simpson={}",
            right.simpson_turns
        );
        assert!(
            left.edge_turns < -0.1,
            "mirrored superhelix edge={}",
            left.edge_turns
        );
        assert!(
            left.simpson_turns < -0.1,
            "mirrored superhelix Simpson={}",
            left.simpson_turns
        );
        assert!((right.edge_turns + left.edge_turns).abs() < 1e-8);
        assert!((right.simpson_turns + left.simpson_turns).abs() < 1e-8);
        assert!(
            right.abs_disagreement < 2e-4,
            "right disagreement={}",
            right.abs_disagreement
        );
        assert!(
            left.abs_disagreement < 2e-4,
            "left disagreement={}",
            left.abs_disagreement
        );
    }

    #[test]
    fn homotopy_residue_decomposition_stays_on_full_branch() {
        let wrapped = signed_superhelix(1.25, 65, false);
        let control: Vec<V3> = (0..wrapped.len())
            .map(|i| [4.0, 0.0, 0.8 * i as f64])
            .collect();
        let reference = [0.0, 0.0, 1.0];
        let full = indicatrix_homotopy(&wrapped, &control, reference, 40).unwrap();
        let residues =
            indicatrix_homotopy_residue_deltas(&wrapped, &control, reference, 40).unwrap();
        assert!(!residues.is_empty());
        assert!(residues.iter().all(|value| value.is_finite()));
        let mean = residues.iter().sum::<f64>() / residues.len() as f64;
        assert!((mean - full.continuous_delta_turns).abs() < 1e-10);
    }

    #[test]
    fn homotopy_residue_decomposition_mirrors_sign() {
        let right = signed_superhelix(1.25, 65, false);
        let left = signed_superhelix(1.25, 65, true);
        let control_right: Vec<V3> = (0..right.len())
            .map(|i| [4.0, 0.0, 0.8 * i as f64])
            .collect();
        let control_left: Vec<V3> = (0..left.len())
            .map(|i| [-4.0, 0.0, 0.8 * i as f64])
            .collect();
        let reference = [0.0, 0.0, 1.0];
        let right_values =
            indicatrix_homotopy_residue_deltas(&right, &control_right, reference, 40).unwrap();
        let left_values =
            indicatrix_homotopy_residue_deltas(&left, &control_left, reference, 40).unwrap();
        let right_mean = right_values.iter().sum::<f64>() / right_values.len() as f64;
        let left_mean = left_values.iter().sum::<f64>() / left_values.len() as f64;
        assert!((right_mean + left_mean).abs() < 1e-10);
    }

    #[test]
    fn homotopy_block_windows_preserve_full_branch_and_mirror_sign() {
        let right = signed_superhelix(1.25, 65, false);
        let left = signed_superhelix(1.25, 65, true);
        let control_right: Vec<V3> = (0..right.len())
            .map(|i| [4.0, 0.0, 0.8 * i as f64])
            .collect();
        let control_left: Vec<V3> = (0..left.len())
            .map(|i| [-4.0, 0.0, 0.8 * i as f64])
            .collect();
        let reference = [0.0, 0.0, 1.0];
        let full = indicatrix_homotopy(&right, &control_right, reference, 40).unwrap();
        let right_values =
            indicatrix_homotopy_block_deltas(&right, &control_right, reference, 40, 0.5).unwrap();
        let left_values =
            indicatrix_homotopy_block_deltas(&left, &control_left, reference, 40, 0.5).unwrap();
        assert!(right_values.len() > 1);
        assert!(right_values.iter().all(|value| value.is_finite()));
        let right_mean = right_values.iter().sum::<f64>() / right_values.len() as f64;
        let left_mean = left_values.iter().sum::<f64>() / left_values.len() as f64;
        assert!((right_mean - full.continuous_delta_turns).abs() < 1e-10);
        assert!((right_mean + left_mean).abs() < 1e-10);
    }

    #[test]
    fn geodesic_differential_closure_is_mirror_antisymmetric() {
        let wrapped = signed_superhelix(1.25, 65, false);
        let control: Vec<V3> = (0..wrapped.len())
            .map(|i| [4.0, 0.0, 0.8 * i as f64])
            .collect();
        let mirrored_wrapped: Vec<V3> = wrapped
            .iter()
            .map(|point| [-point[0], point[1], point[2]])
            .collect();
        let mirrored_control: Vec<V3> = control
            .iter()
            .map(|point| [-point[0], point[1], point[2]])
            .collect();
        let right = geodesic_differential_writhe(&wrapped, &control, 16).unwrap();
        let left = geodesic_differential_writhe(&mirrored_wrapped, &mirrored_control, 16).unwrap();
        assert!(right.is_finite() && left.is_finite());
        assert!((right + left).abs() < 1e-10, "right={right} left={left}");
    }

    #[test]
    fn geodesic_differential_closure_is_invariant_to_joint_reversal() {
        let wrapped = signed_superhelix(1.25, 65, false);
        let control: Vec<V3> = (0..wrapped.len())
            .map(|i| [4.0, 0.0, 0.8 * i as f64])
            .collect();
        let original = geodesic_differential_writhe(&wrapped, &control, 16).unwrap();
        let reversed_wrapped: Vec<V3> = wrapped.iter().copied().rev().collect();
        let reversed_control: Vec<V3> = control.iter().copied().rev().collect();
        let reversed =
            geodesic_differential_writhe(&reversed_wrapped, &reversed_control, 16).unwrap();
        assert!(
            (original - reversed).abs() < 1e-10,
            "original={original} reversed={reversed}"
        );
    }

    #[test]
    fn geodesic_window_diagnostic_preserves_mirror_sign() {
        let right = signed_superhelix(1.25, 65, false);
        let left: Vec<V3> = right
            .iter()
            .map(|point| [-point[0], point[1], point[2]])
            .collect();
        let control_right: Vec<V3> = (0..right.len())
            .map(|i| [4.0, 0.0, 0.8 * i as f64])
            .collect();
        let control_left: Vec<V3> = control_right
            .iter()
            .map(|point| [-point[0], point[1], point[2]])
            .collect();
        let right_values =
            geodesic_differential_window_deltas(&right, &control_right, 0.5, 8).unwrap();
        let left_values =
            geodesic_differential_window_deltas(&left, &control_left, 0.5, 8).unwrap();
        assert_eq!(right_values.len(), left_values.len());
        assert!(
            right_values
                .iter()
                .zip(left_values)
                .all(|(right, left)| (right + left).abs() < 1e-10)
        );
    }

    #[test]
    fn matched_control_cancels_local_term() {
        let wrapped = signed_helix(2.25, 65, false);
        let control: Vec<V3> = wrapped
            .iter()
            .enumerate()
            .map(|(i, _point)| [1.0, 0.0, i as f64 * 0.15])
            .map(|point| scale(point, 1.0))
            .collect();
        let result = differential_writhe(&wrapped, &control, WritheSettings::default()).unwrap();
        assert!(result.edge_delta_turns.abs() > 1e-4);
        assert!(result.abs_delta_disagreement < 2e-3);
    }

    #[test]
    fn reversing_both_matched_chains_preserves_differential_sign() {
        let wrapped = signed_superhelix(2.0, 41, false);
        let control: Vec<V3> = (0..wrapped.len())
            .map(|i| [1.0, 0.0, i as f64 * 0.8])
            .collect();
        let original = differential_writhe(&wrapped, &control, WritheSettings::default()).unwrap();
        let reversed_wrapped: Vec<V3> = wrapped.iter().copied().rev().collect();
        let reversed_control: Vec<V3> = control.iter().copied().rev().collect();
        let reversed = differential_writhe(
            &reversed_wrapped,
            &reversed_control,
            WritheSettings::default(),
        )
        .unwrap();
        assert!((original.edge_delta_turns - reversed.edge_delta_turns).abs() < 1e-10);
        assert!((original.simpson_delta_turns - reversed.simpson_delta_turns).abs() < 1e-10);
    }

    #[test]
    fn closed_planar_polygon_has_zero_writhe() {
        let points = vec![
            [-1.0, -1.0, 0.0],
            [1.0, -1.0, 0.0],
            [1.0, 1.0, 0.0],
            [-1.0, 1.0, 0.0],
        ];
        assert!(closed_edge_vector_writhe(&points).unwrap().abs() < 1e-10);
    }

    #[test]
    fn shared_closure_requires_matching_endpoint_tangents_and_mirror_reverses() {
        let wrapped = vec![
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 2.0],
            [0.0, 0.0, 3.0],
            [0.0, 0.0, 4.0],
        ];
        let control = vec![
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            [-1.0, 0.0, 2.0],
            [0.0, 0.0, 3.0],
            [0.0, 0.0, 4.0],
        ];
        let closure = SharedClosureMap {
            bridge: vec![
                [0.0, 0.0, 5.0],
                [2.0, 0.0, 5.0],
                [2.0, 0.0, -1.0],
                [0.0, 0.0, -1.0],
            ],
            ..Default::default()
        };
        let value = shared_closure_relative_writhe(&wrapped, &control, &closure).unwrap();
        assert!(value.is_finite());
        let mirrored = |points: &[V3]| {
            points
                .iter()
                .map(|point| [-point[0], point[1], point[2]])
                .collect::<Vec<_>>()
        };
        let mirrored_closure = SharedClosureMap {
            bridge: mirrored(&closure.bridge),
            ..closure.clone()
        };
        let mirrored_value = shared_closure_relative_writhe(
            &mirrored(&wrapped),
            &mirrored(&control),
            &mirrored_closure,
        )
        .unwrap();
        assert!((value + mirrored_value).abs() < 1e-10);
        let bad_control = vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 1.0],
            [-1.0, 0.0, 2.0],
            [0.0, 0.0, 3.0],
            [0.0, 0.0, 4.0],
        ];
        assert!(shared_closure_relative_writhe(&wrapped, &bad_control, &closure).is_err());
    }

    #[test]
    fn closure_ensemble_is_deterministic_and_mirror_antisymmetric() {
        let wrapped = signed_superhelix(1.0, 41, false);
        let control: Vec<V3> = (0..wrapped.len())
            .map(|index| [4.0, 0.0, index as f64 * 0.8])
            .collect();
        let settings = ClosureEnsembleSettings {
            samples: 64,
            ..Default::default()
        };
        let first =
            tangent_closure_ensemble_differential_writhe(&wrapped, &control, settings).unwrap();
        let second =
            tangent_closure_ensemble_differential_writhe(&wrapped, &control, settings).unwrap();
        assert_eq!(first, second);
        assert_eq!(first.samples, 64);
        let mirrored_wrapped: Vec<V3> = wrapped
            .iter()
            .map(|point| [-point[0], point[1], point[2]])
            .collect();
        let mirrored_control: Vec<V3> = control
            .iter()
            .map(|point| [-point[0], point[1], point[2]])
            .collect();
        let mirrored = tangent_closure_ensemble_differential_writhe(
            &mirrored_wrapped,
            &mirrored_control,
            settings,
        )
        .unwrap();
        assert!((first.mean_turns + mirrored.mean_turns).abs() < 1e-8);
        assert!((first.lower_turns + mirrored.upper_turns).abs() < 1e-8);
    }

    #[test]
    fn closed_writhe_is_mirror_antisymmetric() {
        let points = signed_superhelix(1.5, 41, false);
        let mirrored = signed_superhelix(1.5, 41, true);
        let right = closed_edge_vector_writhe(&points).unwrap();
        let left = closed_edge_vector_writhe(&mirrored).unwrap();
        assert!((right + left).abs() < 1e-8);
    }

    #[test]
    fn closed_torus_knot_matches_independent_reference() {
        let points: Vec<V3> = (0..400)
            .map(|index| {
                let t = TAU * index as f64 / 400.0;
                let radial = 2.0 + (3.0 * t).cos();
                [
                    radial * (2.0 * t).cos(),
                    radial * (2.0 * t).sin(),
                    (3.0 * t).sin(),
                ]
            })
            .collect();
        let writhe = closed_edge_vector_writhe(&points).unwrap();
        // Parameter orientation is the reverse of the independent table's
        // traversal, so the signed reference is `-3.515571` here.
        assert!((writhe + 3.515571).abs() < 0.02, "writhe={writhe}");
        let mirrored: Vec<V3> = points
            .iter()
            .map(|point| [-point[0], point[1], point[2]])
            .collect();
        let mirrored_writhe = closed_edge_vector_writhe(&mirrored).unwrap();
        assert!((writhe + mirrored_writhe).abs() < 1e-10);
    }

    #[test]
    fn tangent_closure_is_explicit_and_mirror_antisymmetric() {
        let points = signed_superhelix(1.5, 41, false);
        let mirrored = signed_superhelix(1.5, 41, true);
        let right = tangent_closed_edge_vector_writhe(&points, 40.0).unwrap();
        let left = tangent_closed_edge_vector_writhe(&mirrored, 40.0).unwrap();
        assert!(right.is_finite() && left.is_finite());
        assert!((right + left).abs() < 1e-8);
        assert!(tangent_closed_edge_vector_writhe(&points, 0.0).is_err());
    }

    #[test]
    fn hermite_entry_exit_closure_is_mirror_antisymmetric() {
        let points = signed_superhelix(1.5, 41, false);
        let mirrored = signed_superhelix(1.5, 41, true);
        let right = hermite_closed_edge_vector_writhe(&points, 24.0, 16).unwrap();
        let left = hermite_closed_edge_vector_writhe(&mirrored, 24.0, 16).unwrap();
        assert!(right.is_finite() && left.is_finite());
        assert!((right + left).abs() < 1e-8);
        assert!(hermite_closed_edge_vector_writhe(&points, 24.0, 2).is_err());
        assert!(hermite_closed_edge_vector_writhe(&points, 0.0, 16).is_err());
    }

    #[test]
    fn planar_axis_closure_is_mirror_antisymmetric() {
        let points = signed_superhelix(1.5, 41, false);
        let mirrored = signed_superhelix(1.5, 41, true);
        let right = planar_axis_closed_edge_vector_writhe(
            &points,
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            20.0,
            40.0,
        )
        .unwrap();
        let left = planar_axis_closed_edge_vector_writhe(
            &mirrored,
            [0.0, 0.0, 1.0],
            [-1.0, 0.0, 0.0],
            20.0,
            40.0,
        )
        .unwrap();
        assert!(right.is_finite() && left.is_finite());
        assert!((right + left).abs() < 1e-8);
        assert!(
            planar_axis_closed_edge_vector_writhe(
                &points,
                [0.0, 0.0, 1.0],
                [0.0, 0.0, 2.0],
                20.0,
                40.0,
            )
            .is_err()
        );
    }

    #[test]
    fn tangent_indicatrix_is_mirror_antisymmetric() {
        let points = signed_superhelix(1.5, 41, false);
        let mirrored = signed_superhelix(1.5, 41, true);
        let right = tangent_indicatrix_writhe(&points).unwrap();
        let left = tangent_indicatrix_writhe(&mirrored).unwrap();
        assert!((right + left).abs() < 1e-8);
    }

    #[test]
    fn indicatrix_homotopy_is_continuous_from_straight_control() {
        let wrapped = signed_superhelix(1.5, 41, false);
        let control: Vec<V3> = (0..wrapped.len())
            .map(|i| [1.0, 0.0, i as f64 * 0.8])
            .collect();
        let result = indicatrix_homotopy(&wrapped, &control, [0.0, 0.0, 1.0], 40).unwrap();
        assert!(result.raw_delta_turns.is_finite());
        assert!(result.continuous_delta_turns.is_finite());
        assert!(result.max_step_jump_turns < 1.0);
    }
}
