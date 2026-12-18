//! Component-thread phase coherence for backbone geometry.
//!
//! `K(h)` alone cannot discriminate helical from extended backbone topology:
//! any compact fold crosses a generic transverse plane many times. This
//! module adds the observable that sections of a helix carry and sections
//! of an extended strand do not: steady rotation of the section's own
//! anisotropy axis with height. Each lineage thread (a maximal chain of
//! one-to-one component continuations) gets a phase slope in turns/Å and a
//! linearity R² from the unwrapped per-component anisotropy phase.
//!
//! The helical-class gate (`HELICAL_MIN_SLOPE`, `HELICAL_MIN_R2`) is set
//! between analytic classes — the alpha-helix fixture versus the beta-strand
//! null — before any real backbone is classified.

use super::lineage::{ComponentEventKind, LineageGraph};
use super::tube::TubeSection;
use super::twist::{anisotropy_angle, unwrap};
use std::collections::BTreeMap;

/// Minimum |phase slope| in turns/Å for the helical class.
pub const HELICAL_MIN_SLOPE: f64 = 0.05;
/// Minimum phase linearity R² for the helical class.
pub const HELICAL_MIN_R2: f64 = 0.90;

/// Phase coherence of one lineage thread.
#[derive(Clone, Debug)]
pub struct ThreadPhase {
    pub node_ids: Vec<usize>,
    pub span_slices: usize,
    pub height_lo: f64,
    pub height_hi: f64,
    pub slope_turns_per_angstrom: f64,
    pub linearity_r2: f64,
    pub helical_class: bool,
}

/// A fine-density thread with its coarse-density convergence verdict.
///
/// Promotion rule: `helical_class` counts only when `converged` is true.
/// An unconverged thread keeps `helical_class = false` regardless of its
/// raw slope — coarse sampling aliases fast phase rotation into
/// confidently wrong ramps (the 32-slice helix aliases to the wrong sign
/// at R² ≈ 1), so agreement across densities is load-bearing, not optional.
#[derive(Clone, Debug)]
pub struct AuditedThread {
    pub thread: ThreadPhase,
    pub slope_coarse: f64,
    pub converged: bool,
}

/// Minimum fitted centroid-orbit radius in Å for the orbit helical class.
/// An alpha-helix orbits its own axis at the backbone radius (~2.3 Å for
/// Cα); an extended strand's centroids are collinear, so the circle fit
/// fails closed and the radius is reported as zero.
pub const ORBIT_MIN_RADIUS: f64 = 1.0;
/// Minimum phase turns spanned for any helical promotion.
///
/// A sub-turn arc is geometrically indistinguishable from a steadily curving
/// loop, so no thread promotes on slope and linearity alone: it must also
/// complete most of a turn. This is an identifiability requirement, not a
/// tuning knob — it is what refused the 8-slice GFP arc, not the panel.
pub const MIN_TURNS_SPANNED: f64 = 0.75;

/// Centroid-orbit coherence of one lineage thread.
///
/// Unlike section anisotropy, the centroid orbit is tilt-independent: a
/// helix parallel to the sectioning axis pierces successive planes along a
/// circle of the backbone radius, while an extended strand's centroids stay
/// put. The slope convention matches `ThreadPhase` (turns/Å, unwrapped).
#[derive(Clone, Debug)]
pub struct OrbitThread {
    pub node_ids: Vec<usize>,
    pub span_slices: usize,
    pub height_lo: f64,
    pub height_hi: f64,
    pub slope_turns_per_angstrom: f64,
    pub linearity_r2: f64,
    pub orbit_radius: f64,
    pub fit_ok: bool,
    pub helical_class: bool,
}

/// Relative slope tolerance for the convergence audit.
pub const AUDIT_REL_TOL: f64 = 0.25;
/// Absolute slope floor below which any two near-zero slopes agree.
pub const AUDIT_ABS_FLOOR: f64 = 0.02;
/// Minimum height-interval overlap (fraction of the shorter span) to match
/// coarse and fine threads.
pub const AUDIT_MIN_OVERLAP: f64 = 0.5;

fn event_kinds(graph: &LineageGraph) -> BTreeMap<usize, Vec<ComponentEventKind>> {
    let mut kinds: BTreeMap<usize, Vec<ComponentEventKind>> = BTreeMap::new();
    for event in &graph.events {
        kinds.entry(event.node).or_default().push(event.kind);
    }
    kinds
}

/// Extract maximal one-to-one continuation threads, breaking at merges,
/// splits, isolated nodes, and ambiguous events. Births open threads and
/// deaths close them.
pub fn continuation_threads(graph: &LineageGraph) -> Vec<Vec<usize>> {
    let mut outgoing: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    let mut incoming_count: BTreeMap<usize, usize> = BTreeMap::new();
    for edge in &graph.edges {
        outgoing.entry(edge.from).or_default().push(edge.to);
        *incoming_count.entry(edge.to).or_insert(0) += 1;
    }
    let kinds = event_kinds(graph);
    let blocked = |node: usize| {
        kinds.get(&node).is_some_and(|list| {
            list.contains(&ComponentEventKind::Merge)
                || list.contains(&ComponentEventKind::Split)
                || list.contains(&ComponentEventKind::Isolated)
                || list.contains(&ComponentEventKind::Ambiguous)
        })
    };
    let mut threads = Vec::new();
    for node in graph.nodes.iter().map(|node| node.id) {
        if blocked(node) {
            continue;
        }
        let starts = incoming_count.get(&node).copied().unwrap_or(0) != 1;
        if !starts {
            continue;
        }
        let mut thread = vec![node];
        let mut current = node;
        while let Some(next) = outgoing.get(&current).and_then(|outs| {
            if outs.len() == 1 && !blocked(outs[0]) {
                Some(outs[0])
            } else {
                None
            }
        }) {
            if incoming_count.get(&next).copied().unwrap_or(0) != 1 {
                break;
            }
            thread.push(next);
            current = next;
        }
        threads.push(thread);
    }
    threads
}

/// Unwrapped phase slope (turns/Å) and linearity R².
///
/// Anisotropy phases are π-periodic, so they are halved before regression to
/// match the reported twist convention; orbit angles are already material
/// angles and must not be halved. A thread with zero phase variance is
/// perfectly linear with slope zero.
fn phase_regression(
    heights: &[f64],
    psi: &[f64],
    halve_angles: bool,
) -> Result<(f64, f64), String> {
    if heights.len() != psi.len() || heights.len() < 2 {
        return Err("phase regression needs at least two matched samples".into());
    }
    for value in heights.iter().chain(psi.iter()) {
        if !value.is_finite() {
            return Err("non-finite phase regression input".into());
        }
    }
    let unwrapped = unwrap(psi);
    let half: Vec<f64> = if halve_angles {
        unwrapped.iter().map(|angle| angle / 2.0).collect()
    } else {
        unwrapped
    };
    let n = half.len() as f64;
    let mean_height = heights.iter().sum::<f64>() / n;
    let mean_phase = half.iter().sum::<f64>() / n;
    let mut numerator = 0.0;
    let mut denominator = 0.0;
    let mut total = 0.0;
    for (height, phase) in heights.iter().zip(&half) {
        numerator += (height - mean_height) * (phase - mean_phase);
        denominator += (height - mean_height).powi(2);
        total += (phase - mean_phase).powi(2);
    }
    if denominator <= 1e-12 {
        return Err("degenerate thread height range".into());
    }
    let slope_radians = numerator / denominator;
    let mut residual = 0.0;
    for (height, phase) in heights.iter().zip(&half) {
        let fitted = mean_phase + slope_radians * (height - mean_height);
        residual += (phase - fitted).powi(2);
    }
    let r2 = if total <= 1e-18 {
        1.0
    } else {
        1.0 - residual / total
    };
    Ok((slope_radians / (2.0 * std::f64::consts::PI), r2))
}

/// Phase coherence of every continuation thread with at least four nodes.
///
/// Shorter threads carry no meaningful slope and are omitted rather than
/// classified.
pub fn thread_phases(
    sections: &[TubeSection],
    graph: &LineageGraph,
) -> Result<Vec<ThreadPhase>, String> {
    let by_id: BTreeMap<usize, &super::lineage::ComponentNode> =
        graph.nodes.iter().map(|node| (node.id, node)).collect();
    let mut out = Vec::new();
    for thread in continuation_threads(graph) {
        if thread.len() < 4 {
            continue;
        }
        let mut heights = Vec::with_capacity(thread.len());
        let mut psi = Vec::with_capacity(thread.len());
        let mut first_slice = usize::MAX;
        let mut last_slice = 0;
        for node_id in &thread {
            let node = by_id
                .get(node_id)
                .copied()
                .ok_or_else(|| format!("thread references missing node {node_id}"))?;
            let component = sections
                .get(node.slice_index)
                .and_then(|section| section.components.get(node.component_index))
                .ok_or_else(|| format!("thread references missing component {node_id}"))?;
            heights.push(node.height);
            psi.push(anisotropy_angle(
                component.qxx,
                component.qyy,
                component.qxy,
            ));
            first_slice = first_slice.min(node.slice_index);
            last_slice = last_slice.max(node.slice_index);
        }
        let (slope_turns_per_angstrom, linearity_r2) = phase_regression(&heights, &psi, true)?;
        let height_lo = heights.iter().copied().fold(f64::INFINITY, f64::min);
        let height_hi = heights.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let turns_spanned = (height_hi - height_lo) * slope_turns_per_angstrom.abs();
        out.push(ThreadPhase {
            node_ids: thread,
            span_slices: last_slice - first_slice + 1,
            height_lo,
            height_hi,
            slope_turns_per_angstrom,
            linearity_r2,
            helical_class: slope_turns_per_angstrom.abs() >= HELICAL_MIN_SLOPE
                && linearity_r2 >= HELICAL_MIN_R2
                && turns_spanned >= MIN_TURNS_SPANNED,
        });
    }
    Ok(out)
}

/// Algebraic (Kasa) circle fit to transverse centroid positions.
///
/// Returns the fitted center and radius. Collinear or degenerate point sets
/// fail closed instead of returning a spurious large-radius circle.
pub fn fit_orbit(points: &[[f64; 2]]) -> Result<([f64; 2], f64), String> {
    if points.len() < 3 {
        return Err("orbit fit needs at least three centroids".into());
    }
    for point in points {
        if !point[0].is_finite() || !point[1].is_finite() {
            return Err("non-finite orbit centroid".into());
        }
    }
    let n = points.len() as f64;
    let (mut sx, mut sy, mut sxx, mut syy, mut sxy, mut sxz, mut syz, mut sz) =
        (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    for point in points {
        let (x, y) = (point[0], point[1]);
        let z = x * x + y * y;
        sx += x;
        sy += y;
        sxx += x * x;
        syy += y * y;
        sxy += x * y;
        sxz += x * z;
        syz += y * z;
        sz += z;
    }
    // Normal equations for x²+y²+Dx+Ey+F=0.
    let rows = [[sxx, sxy, sx, -sxz], [sxy, syy, sy, -syz], [sx, sy, n, -sz]];
    let det = det3([
        [rows[0][0], rows[0][1], rows[0][2]],
        [rows[1][0], rows[1][1], rows[1][2]],
        [rows[2][0], rows[2][1], rows[2][2]],
    ]);
    let scale = sxx + syy + sx.abs() + sy.abs() + n;
    if !det.is_finite() || det.abs() <= 1e-9 * scale.powi(3).max(1.0) {
        return Err("degenerate orbit point set".into());
    }
    let d = det3([
        [rows[0][3], rows[0][1], rows[0][2]],
        [rows[1][3], rows[1][1], rows[1][2]],
        [rows[2][3], rows[2][1], rows[2][2]],
    ]) / det;
    let e = det3([
        [rows[0][0], rows[0][3], rows[0][2]],
        [rows[1][0], rows[1][3], rows[1][2]],
        [rows[2][0], rows[2][3], rows[2][2]],
    ]) / det;
    let f = det3([
        [rows[0][0], rows[0][1], rows[0][3]],
        [rows[1][0], rows[1][1], rows[1][3]],
        [rows[2][0], rows[2][1], rows[2][3]],
    ]) / det;
    let center = [-d / 2.0, -e / 2.0];
    let radius_squared = (d * d + e * e) / 4.0 - f;
    if !center[0].is_finite() || !center[1].is_finite() || !radius_squared.is_finite() {
        return Err("non-finite orbit fit".into());
    }
    Ok((center, radius_squared.max(0.0).sqrt()))
}

fn det3(m: [[f64; 3]; 3]) -> f64 {
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

/// Centroid-orbit coherence of every continuation thread with at least four
/// nodes, mirroring `thread_phases`.
///
/// Angles are measured about the fitted orbit center and unwrapped before
/// regression. Threads whose centroids admit no circle (collinear
/// extended-strand tracks) are reported with `fit_ok = false`, zero radius,
/// and no helical class — never silently dropped or defaulted helical.
pub fn orbit_threads(graph: &LineageGraph) -> Result<Vec<OrbitThread>, String> {
    let by_id: BTreeMap<usize, &super::lineage::ComponentNode> =
        graph.nodes.iter().map(|node| (node.id, node)).collect();
    let mut out = Vec::new();
    for thread in continuation_threads(graph) {
        if thread.len() < 4 {
            continue;
        }
        let mut heights = Vec::with_capacity(thread.len());
        let mut positions = Vec::with_capacity(thread.len());
        let mut first_slice = usize::MAX;
        let mut last_slice = 0;
        for node_id in &thread {
            let node = by_id
                .get(node_id)
                .copied()
                .ok_or_else(|| format!("orbit thread references missing node {node_id}"))?;
            heights.push(node.height);
            positions.push(node.centroid);
            first_slice = first_slice.min(node.slice_index);
            last_slice = last_slice.max(node.slice_index);
        }
        let height_lo = heights.iter().copied().fold(f64::INFINITY, f64::min);
        let height_hi = heights.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let base = OrbitThread {
            node_ids: thread,
            span_slices: last_slice - first_slice + 1,
            height_lo,
            height_hi,
            slope_turns_per_angstrom: 0.0,
            linearity_r2: 0.0,
            orbit_radius: 0.0,
            fit_ok: false,
            helical_class: false,
        };
        let (center, radius) = match fit_orbit(&positions) {
            Ok(fit) => fit,
            Err(_) => {
                out.push(base);
                continue;
            }
        };
        if radius < ORBIT_MIN_RADIUS {
            out.push(OrbitThread {
                orbit_radius: radius,
                ..base
            });
            continue;
        }
        let angles: Vec<f64> = positions
            .iter()
            .map(|point| (point[1] - center[1]).atan2(point[0] - center[0]))
            .collect();
        let (slope_turns_per_angstrom, linearity_r2) = phase_regression(&heights, &angles, false)?;
        let turns_spanned = (height_hi - height_lo) * slope_turns_per_angstrom.abs();
        out.push(OrbitThread {
            slope_turns_per_angstrom,
            linearity_r2,
            orbit_radius: radius,
            fit_ok: true,
            helical_class: slope_turns_per_angstrom.abs() >= HELICAL_MIN_SLOPE
                && linearity_r2 >= HELICAL_MIN_R2
                && turns_spanned >= MIN_TURNS_SPANNED,
            ..base
        });
    }
    Ok(out)
}

#[derive(Clone, Copy)]
struct ThreadSig {
    lo: f64,
    hi: f64,
    slope: f64,
    class: bool,
}

impl From<&ThreadPhase> for ThreadSig {
    fn from(thread: &ThreadPhase) -> Self {
        Self {
            lo: thread.height_lo,
            hi: thread.height_hi,
            slope: thread.slope_turns_per_angstrom,
            class: thread.helical_class,
        }
    }
}

impl From<&OrbitThread> for ThreadSig {
    fn from(thread: &OrbitThread) -> Self {
        Self {
            lo: thread.height_lo,
            hi: thread.height_hi,
            slope: thread.slope_turns_per_angstrom,
            class: thread.helical_class,
        }
    }
}

/// Shared convergence core: match by height-interval overlap, require class
/// agreement and slope agreement. Returns (converged, coarse slope or NaN).
fn audit_sigs(coarse: &[ThreadSig], fine: &[ThreadSig]) -> Vec<(bool, f64)> {
    fine.iter()
        .map(|candidate| {
            let mut best_overlap = 0.0;
            let mut best_slope = f64::NAN;
            let mut best_class = false;
            for other in coarse {
                let lo = candidate.lo.max(other.lo);
                let hi = candidate.hi.min(other.hi);
                let overlap = (hi - lo).max(0.0);
                let shorter = (candidate.hi - candidate.lo).min(other.hi - other.lo);
                let score = if shorter > 1e-12 {
                    overlap / shorter
                } else {
                    0.0
                };
                if score > best_overlap {
                    best_overlap = score;
                    best_slope = other.slope;
                    best_class = other.class;
                }
            }
            if best_overlap < AUDIT_MIN_OVERLAP || best_slope.is_nan() {
                return (false, f64::NAN);
            }
            let allowed = (AUDIT_REL_TOL * candidate.slope.abs()).max(AUDIT_ABS_FLOOR);
            let converged =
                candidate.class == best_class && (candidate.slope - best_slope).abs() <= allowed;
            (converged, best_slope)
        })
        .collect()
}

/// A fine-density orbit thread with its coarse-density convergence verdict,
/// mirroring `AuditedThread`.
#[derive(Clone, Debug)]
pub struct AuditedOrbit {
    pub thread: OrbitThread,
    pub slope_coarse: f64,
    pub converged: bool,
}

/// Audit fine-density orbit threads against coarse-density orbit threads.
/// The promotion rule matches `audit_threads`: only converged helical-class
/// threads count.
pub fn audit_orbits(coarse: &[OrbitThread], fine: &[OrbitThread]) -> Vec<AuditedOrbit> {
    let coarse_sigs: Vec<ThreadSig> = coarse.iter().map(ThreadSig::from).collect();
    let fine_sigs: Vec<ThreadSig> = fine.iter().map(ThreadSig::from).collect();
    let verdicts = audit_sigs(&coarse_sigs, &fine_sigs);
    fine.iter()
        .zip(verdicts)
        .map(|(thread, (converged, slope_coarse))| AuditedOrbit {
            thread: OrbitThread {
                helical_class: thread.helical_class && converged,
                ..thread.clone()
            },
            slope_coarse,
            converged,
        })
        .collect()
}

/// Audit fine-density threads against coarse-density threads.
///
/// Each fine thread is matched to the coarse thread with the largest
/// height-interval overlap; the verdict requires overlap, class agreement,
/// and slope agreement within `AUDIT_REL_TOL` (relative) or
/// `AUDIT_ABS_FLOOR` (absolute, for near-zero slopes). Unmatched fine
/// threads are reported unconverged rather than dropped.
pub fn audit_threads(coarse: &[ThreadPhase], fine: &[ThreadPhase]) -> Vec<AuditedThread> {
    let coarse_sigs: Vec<ThreadSig> = coarse.iter().map(ThreadSig::from).collect();
    let fine_sigs: Vec<ThreadSig> = fine.iter().map(ThreadSig::from).collect();
    let verdicts = audit_sigs(&coarse_sigs, &fine_sigs);
    fine.iter()
        .zip(verdicts)
        .map(|(thread, (converged, slope_coarse))| AuditedThread {
            thread: ThreadPhase {
                helical_class: thread.helical_class && converged,
                ..thread.clone()
            },
            slope_coarse,
            converged,
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn regression_recovers_known_slope_and_perfect_linearity() {
        let heights: Vec<f64> = (0..10).map(|i| i as f64 * 0.5).collect();
        // Half-angle phase advancing 0.1 turns per unit height.
        let psi: Vec<f64> = heights
            .iter()
            .map(|h| 2.0 * 2.0 * std::f64::consts::PI * 0.1 * h)
            .collect();
        let (slope, r2) = phase_regression(&heights, &psi, true).unwrap();
        assert!((slope - 0.1).abs() < 1e-9, "slope={slope}");
        assert!((r2 - 1.0).abs() < 1e-9, "r2={r2}");
    }

    #[test]
    fn constant_phase_is_linear_with_zero_slope() {
        let heights: Vec<f64> = (0..6).map(|i| i as f64).collect();
        let psi = vec![0.7; 6];
        let (slope, r2) = phase_regression(&heights, &psi, true).unwrap();
        assert!(slope.abs() < 1e-12, "slope={slope}");
        assert!((r2 - 1.0).abs() < 1e-12, "r2={r2}");
    }

    fn phase_for_test(slope: f64, class: bool) -> ThreadPhase {
        ThreadPhase {
            node_ids: vec![0, 1, 2, 3],
            span_slices: 4,
            height_lo: 0.0,
            height_hi: 10.0,
            slope_turns_per_angstrom: slope,
            linearity_r2: 0.99,
            helical_class: class,
        }
    }

    #[test]
    fn audit_accepts_matching_threads() {
        let coarse = vec![phase_for_test(0.18, true)];
        let fine = vec![phase_for_test(0.185, true)];
        let audited = audit_threads(&coarse, &fine);
        assert_eq!(audited.len(), 1);
        assert!(audited[0].converged);
        assert!(audited[0].thread.helical_class);
    }

    #[test]
    fn audit_rejects_aliased_slopes_despite_class_agreement() {
        // The 32-slice helix aliases to the wrong sign at R² ≈ 1 with the
        // raw gate still firing: slope agreement must reject it.
        let coarse = vec![phase_for_test(-0.11, true)];
        let fine = vec![phase_for_test(0.179, true)];
        let audited = audit_threads(&coarse, &fine);
        assert_eq!(audited.len(), 1);
        assert!(!audited[0].converged);
        assert!(!audited[0].thread.helical_class);
    }

    #[test]
    fn audit_accepts_stable_null_threads() {
        let coarse = vec![phase_for_test(0.0, false)];
        let fine = vec![phase_for_test(0.001, false)];
        let audited = audit_threads(&coarse, &fine);
        assert!(audited[0].converged);
        assert!(!audited[0].thread.helical_class);
    }

    #[test]
    fn audit_fails_closed_without_overlap() {
        let coarse = vec![ThreadPhase {
            height_lo: 100.0,
            height_hi: 110.0,
            ..phase_for_test(0.18, true)
        }];
        let fine = vec![phase_for_test(0.185, true)];
        let audited = audit_threads(&coarse, &fine);
        assert!(!audited[0].converged);
        assert!(!audited[0].thread.helical_class);
    }

    #[test]
    fn orbit_fit_recovers_circle_and_rejects_line() {
        let mut circle = Vec::new();
        for i in 0..12 {
            let a = i as f64 / 12.0 * 2.0 * std::f64::consts::PI;
            circle.push([2.3 * a.cos() + 0.5, 2.3 * a.sin() - 0.3]);
        }
        let (center, radius) = fit_orbit(&circle).unwrap();
        assert!((center[0] - 0.5).abs() < 1e-9, "center={center:?}");
        assert!((center[1] + 0.3).abs() < 1e-9, "center={center:?}");
        assert!((radius - 2.3).abs() < 1e-9, "radius={radius}");
        let line: Vec<[f64; 2]> = (0..12).map(|i| [i as f64 * 0.7, 0.0]).collect();
        assert!(fit_orbit(&line).is_err());
        assert!(fit_orbit(&circle[..2]).is_err());
    }

    #[test]
    fn regression_rejects_degenerate_input() {
        assert!(phase_regression(&[1.0], &[0.5], true).is_err());
        assert!(phase_regression(&[1.0, 1.0, 1.0], &[0.1, 0.2, 0.3], true).is_err());
        assert!(phase_regression(&[0.0, 1.0], &[0.0, f64::NAN], true).is_err());
    }
}
