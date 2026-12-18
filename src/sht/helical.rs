//! Paper-model helical SHT.
//!
//! This module approximates the paper's solid `Omega = union_j tube(gamma_j, r0)`
//! directly, intersects that solid with transverse planes, preserves
//! every connected component `K(h)`, and reports both the paper's raw
//! area moments and the translation-invariant central moments used for
//! the reported twist.  Raster resolution is an explicit numerical
//! parameter and callers should perform convergence checks for scientific
//! use.
use crate::geom::axis::{pca_axis, project_heights};
use crate::geom::vec3::{V3, normalize as normalize_vec};
use crate::io::Duplex;
use crate::sht::frame::transverse_frame;
use crate::sht::lineage::{LineageGraph, LineageSettings, track_sections};
use crate::sht::sequence::{GeometryResidue, ShtComponentRef, ShtResidueAssignment};
use crate::sht::sigma::{DEFAULT_BP_PER_TURN, global_sigma, relaxed_twist};
use crate::sht::tube::{PlanarComponent, RasterSettings, TubeSection, TubeSlicer};
use crate::sht::twist::{anisotropy_angle, derivative, moment_twist_density, trapz, unwrap};

/// Height-axis choice for the paper tube model.
#[derive(Clone, Debug)]
pub enum HelicalAxisChoice {
    /// The paper's practical PCA/default-axis path.
    Pca,
    /// Theorem-5 objective as written: maximize the integrated raw
    /// anisotropy energy of actual tube sections.
    RawAnisotropy,
    /// Theorem-5 objective on translation-invariant central moments.
    ///
    /// The paper defines `Q(h)` with raw second moments but also claims
    /// the signature is invariant under global Euclidean motions. Those
    /// two statements conflict: raw moments mix the centroid position
    /// into the anisotropy phase. This variant keeps the stated
    /// objective and substitutes central moments about each section's
    /// centroid, which is what the invariance claim requires. It is an
    /// explicit, separately reported experimental axis, not a silent
    /// replacement for `RawAnisotropy`.
    CenteredAnisotropy,
}

/// Second-moment basis for the anisotropy objective.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum MomentBasis {
    /// Raw moments about the projected slice origin (paper literal form).
    Raw,
    /// Central moments about the slice centroid (translation invariant).
    Central,
}

/// Bounded deterministic search settings for the anisotropy axis objective
/// (raw or centered). The search is intentionally explicit because every
/// candidate requires a full raster section evaluation.
#[derive(Clone, Debug)]
pub struct RawAxisSearchSettings {
    pub candidate_directions: usize,
    pub refinement_rounds: usize,
    pub refinement_directions: usize,
    pub evaluation_slices: usize,
    pub initial_step: f64,
}

impl Default for RawAxisSearchSettings {
    fn default() -> Self {
        Self {
            candidate_directions: 48,
            refinement_rounds: 4,
            refinement_directions: 16,
            evaluation_slices: 24,
            initial_step: 0.10,
        }
    }
}

#[derive(Clone, Debug)]
pub struct HelicalSettings {
    pub requested_slices: usize,
    pub bp_per_turn: f64,
    pub axis: HelicalAxisChoice,
    pub raw_axis_search: RawAxisSearchSettings,
    pub raster: RasterSettings,
    /// `atan2` is undefined at the transverse origin.  Such slices are
    /// explicitly marked as having zero axis-winding density rather than
    /// inventing a phase.
    pub axis_winding_min_radius: f64,
    /// Gates for recording component connections across adjacent heights.
    pub lineage: LineageSettings,
}

impl Default for HelicalSettings {
    fn default() -> Self {
        Self {
            requested_slices: 100,
            bp_per_turn: DEFAULT_BP_PER_TURN,
            axis: HelicalAxisChoice::Pca,
            raw_axis_search: RawAxisSearchSettings::default(),
            raster: RasterSettings::default(),
            // A centered straight duplex has no defined projected
            // winding angle. This matches the paper's r_min masking
            // recommendation and prevents raster-level origin noise
            // from becoming apparent writhe.
            axis_winding_min_radius: 0.5,
            lineage: LineageSettings::default(),
        }
    }
}

#[derive(Clone, Debug)]
pub struct HelicalSlice {
    pub height: f64,
    /// The paper's K(h): connected components of the actual tube section.
    pub components: Vec<PlanarComponent>,
    /// Aggregate raw A(h), M(h), Q(h).
    pub aggregate: PlanarComponent,
    pub centroid: [f64; 2],
    /// Anisotropy phase from central second moments about the slice
    /// centroid (translation invariant; used for reported twist).
    pub psi: f64,
    pub theta: f64,
    pub rho_twist: f64,
    /// Anisotropy phase from the paper's literal raw moments about the
    /// slice origin. Retained for provenance; it moves with a global
    /// translation and is not used for the reported twist.
    pub psi_raw: f64,
    pub theta_raw: f64,
    pub rho_twist_raw: f64,
    /// Paper's projected axis-winding proxy, not Gauss writhe.
    pub rho_axis_winding: f64,
}

#[derive(Clone, Debug)]
pub struct HelicalProfile {
    pub entry_id: String,
    pub chain_ids: [String; 2],
    pub axis: V3,
    pub axis_choice: HelicalAxisChoice,
    pub transverse_frame: (V3, V3),
    /// Numerical quadrature resolution used to generate every section.
    pub cell_size: f64,
    pub axial_length: f64,
    /// Reported twist from central second moments (translation invariant).
    pub twist_turns: f64,
    /// Raw-moment twist for direct comparison with the paper's literal
    /// formula. Not the reported value.
    pub twist_turns_raw: f64,
    pub axis_winding_turns: f64,
    /// Mean of the detrended transverse centroid residual used as the
    /// origin of the projected axis-winding proxy (numerically ~0).
    pub axis_winding_reference: [f64; 2],
    pub relaxed_twist_turns: f64,
    /// Exactly the paper formula with the axis-winding proxy.  It is
    /// retained for faithful comparison, not promoted to topological Lk.
    pub sigma_axis_winding: f64,
    /// Component identities and topology changes across height.
    pub lineage: LineageGraph,
    pub slices: Vec<HelicalSlice>,
}

impl HelicalProfile {
    /// Materialize caller-supplied residue-to-SHT assignments as geometry rows.
    ///
    /// A slice/component index is provenance, not base identity. The method
    /// validates every index against this profile and rejects a lineage node
    /// whose recorded slice/component does not match the assignment.
    pub fn geometry_residues_from_assignments(
        &self,
        assignments: &[ShtResidueAssignment],
    ) -> Result<Vec<GeometryResidue>, String> {
        assignments
            .iter()
            .map(|assignment| {
                let slice = self.slices.get(assignment.slice_index).ok_or_else(|| {
                    format!(
                        "SHT slice index {} is outside profile",
                        assignment.slice_index
                    )
                })?;
                if let Some(component_index) = assignment.component_index {
                    if slice.components.get(component_index).is_none() {
                        return Err(format!(
                            "SHT component index {} is outside slice {}",
                            component_index, assignment.slice_index
                        ));
                    }
                } else if assignment.lineage_node_id.is_some() {
                    return Err(
                        "lineage node requires an explicit connected-component index".into(),
                    );
                }
                if let Some(lineage_node_id) = assignment.lineage_node_id {
                    let node = self.lineage.node(lineage_node_id).ok_or_else(|| {
                        format!("lineage node index {lineage_node_id} is outside profile")
                    })?;
                    if node.slice_index != assignment.slice_index
                        || Some(node.component_index) != assignment.component_index
                    {
                        return Err(format!(
                            "lineage node {lineage_node_id} does not match SHT slice/component"
                        ));
                    }
                }
                GeometryResidue::new(assignment.key.clone(), Some(slice.height)).map(|row| {
                    row.with_sht_source(ShtComponentRef::new(
                        assignment.slice_index,
                        assignment.component_index,
                        assignment.lineage_node_id,
                    ))
                })
            })
            .collect()
    }
}

/// Analyze a duplex with the tube-section model from `HelixDNA_SHT`.
///
/// `RawAnisotropy` evaluates the paper's raw-energy objective on tube sections.
pub fn analyze_helical(
    duplex: &Duplex,
    settings: &HelicalSettings,
) -> Result<HelicalProfile, String> {
    analyze_helical_with_axis(duplex, settings, None)
}

/// Analyze with an optional frozen height axis.
///
/// Convergence checks must compare the same geometric quantity at two
/// raster resolutions. Running the Theorem-5 axis search again at the
/// finer resolution can select a different axis, which changes the
/// projected heights and silently conflates axis drift with raster
/// convergence. Passing `Some(coarse.axis)` here freezes the axis for
/// the fine run. `None` preserves normal per-call axis selection.
pub fn analyze_helical_with_axis(
    duplex: &Duplex,
    settings: &HelicalSettings,
    fixed_axis: Option<V3>,
) -> Result<HelicalProfile, String> {
    if settings.requested_slices < 2 {
        return Err("requested_slices must be at least two".into());
    }
    if !settings.axis_winding_min_radius.is_finite() || settings.axis_winding_min_radius < 0.0 {
        return Err("axis_winding_min_radius must be finite and non-negative".into());
    }
    let mut strands = [Vec::new(), Vec::new()];
    for nt in &duplex.nucleotides {
        if nt.strand_index < 2 {
            strands[nt.strand_index].push(nt.coordinate);
        }
    }
    if strands.iter().any(|s| s.len() < 2) {
        return Err("need at least two ordered C4' positions in each strand".into());
    }
    let coordinates: Vec<V3> = strands.iter().flatten().copied().collect();
    let axis = match fixed_axis {
        // Preserve the supplied orientation: flipping the axis reverses
        // the height order and is not equivalent for slice pairing.
        Some(axis) => normalize_vec(axis).ok_or("fixed height axis must be finite and non-zero")?,
        None => select_axis(&strands, &coordinates, settings)?,
    };
    let frame = transverse_frame(axis)?;
    let heights = project_heights(&coordinates, axis);
    let min_h = heights.iter().copied().fold(f64::INFINITY, f64::min) - settings.raster.tube_radius;
    let max_h =
        heights.iter().copied().fold(f64::NEG_INFINITY, f64::max) + settings.raster.tube_radius;
    if !min_h.is_finite() || !max_h.is_finite() || max_h <= min_h {
        return Err("degenerate projected tube heights".into());
    }
    let centers: Vec<f64> = (0..settings.requested_slices)
        .map(|i| min_h + (i as f64 + 0.5) * (max_h - min_h) / settings.requested_slices as f64)
        .collect();
    let slicer = TubeSlicer::new(
        [&strands[0], &strands[1]],
        axis,
        frame.0,
        frame.1,
        settings.raster,
    )?;
    let sections: Vec<TubeSection> = centers
        .iter()
        .map(|h| slicer.section(*h))
        .collect::<Result<_, _>>()?;

    let mut valid = Vec::new();
    for section in sections {
        if let Some(aggregate) = section.aggregate() {
            let centroid = aggregate
                .centroid()
                .ok_or("non-positive aggregate section area")?;
            valid.push((section, aggregate, centroid));
        }
    }
    if valid.len() < 2 {
        return Err("fewer than two non-empty tube sections".into());
    }
    let lineage_sections: Vec<TubeSection> = valid
        .iter()
        .map(|(section, _, _)| section.clone())
        .collect();
    let lineage = track_sections(&lineage_sections, settings.lineage)?;
    let hs: Vec<f64> = valid.iter().map(|(s, _, _)| s.height).collect();
    // Raw moments mix the projected centroid position into the
    // anisotropy phase, so they change under a global translation even
    // though the paper claims Euclidean invariance. The reported phase,
    // twist, and anisotropy energy therefore use central moments about
    // each section's centroid. Raw values are still computed for
    // provenance and direct comparison.
    let psi_raw: Vec<f64> = valid
        .iter()
        .map(|(_, q, _)| anisotropy_angle(q.qxx, q.qyy, q.qxy))
        .collect();
    let psi: Vec<f64> = valid
        .iter()
        .map(|(_, q, _)| {
            let [cxx, cyy, cxy] = q.central_second_moments().unwrap_or([q.qxx, q.qyy, q.qxy]);
            anisotropy_angle(cxx, cyy, cxy)
        })
        .collect();
    let rho_twist = moment_twist_density(&hs, &psi)?;
    let rho_twist_raw = moment_twist_density(&hs, &psi_raw)?;
    let centroids: Vec<[f64; 2]> = valid.iter().map(|(_, _, c)| *c).collect();
    // A projected winding angle needs an origin, and a global projected
    // origin is not translation invariant.  We therefore remove the best
    // straight-line drift of the centroid path in the transverse plane
    // and measure the winding of the residual about its zero mean:
    //
    //   c_i(h) = a + b h + r_i,   phase_i = atan2(r_i.y, r_i.x).
    //
    // The residual is invariant under translation and under adding an
    // arbitrary linear transverse drift (i.e. an axis tilt), and it has
    // zero mean by construction.  A straight duplex therefore has no
    // winding instead of a spurious half-turn from the line passing
    // through the reference point.  This is still a projected proxy,
    // not Gauss writhe, and `r_min` masks residual noise near zero.
    let residual = detrend_centroids(&hs, &centroids)?;
    let reference = [
        residual.iter().map(|c| c[0]).sum::<f64>() / residual.len() as f64,
        residual.iter().map(|c| c[1]).sum::<f64>() / residual.len() as f64,
    ];
    let relative: Vec<[f64; 2]> = residual
        .iter()
        .map(|c| [c[0] - reference[0], c[1] - reference[1]])
        .collect();
    let mut rho_winding = vec![0.0; hs.len()];
    let kept: Vec<usize> = relative
        .iter()
        .enumerate()
        .filter_map(|(i, c)| (c[0].hypot(c[1]) >= settings.axis_winding_min_radius).then_some(i))
        .collect();
    if kept.len() >= 2 {
        let h: Vec<f64> = kept.iter().map(|&i| hs[i]).collect();
        let phi: Vec<f64> = kept
            .iter()
            .map(|&i| relative[i][1].atan2(relative[i][0]))
            .collect();
        let dphi = derivative(&h, &unwrap(&phi))?;
        for (slot, value) in kept.iter().zip(dphi) {
            rho_winding[*slot] = value / (2.0 * std::f64::consts::PI);
        }
    }
    let twist_turns = trapz(&hs, &rho_twist)?;
    let twist_turns_raw = trapz(&hs, &rho_twist_raw)?;
    let winding_turns = trapz(&hs, &rho_winding)?;
    let base_pairs = strands[0].len().min(strands[1].len());
    let relaxed = relaxed_twist(base_pairs, settings.bp_per_turn)?;
    let sigma = global_sigma(twist_turns, winding_turns, relaxed)?;
    let slices = valid
        .into_iter()
        .enumerate()
        .map(|(i, (section, aggregate, centroid))| HelicalSlice {
            height: section.height,
            components: section.components,
            aggregate,
            centroid,
            psi: psi[i],
            theta: psi[i] / 2.0,
            rho_twist: rho_twist[i],
            psi_raw: psi_raw[i],
            theta_raw: psi_raw[i] / 2.0,
            rho_twist_raw: rho_twist_raw[i],
            rho_axis_winding: rho_winding[i],
        })
        .collect();
    Ok(HelicalProfile {
        entry_id: duplex.entry_id.clone(),
        chain_ids: duplex.chain_ids.clone(),
        axis,
        axis_choice: settings.axis.clone(),
        transverse_frame: frame,
        cell_size: settings.raster.cell_size,
        axial_length: max_h - min_h,
        twist_turns,
        twist_turns_raw,
        axis_winding_turns: winding_turns,
        axis_winding_reference: reference,
        relaxed_twist_turns: relaxed,
        sigma_axis_winding: sigma,
        lineage,
        slices,
    })
}

/// Remove the least-squares straight-line drift from a projected centroid
/// path, returning the transverse residual with zero mean.
fn detrend_centroids(heights: &[f64], centroids: &[[f64; 2]]) -> Result<Vec<[f64; 2]>, String> {
    if heights.len() != centroids.len() || heights.len() < 2 {
        return Err("detrend needs at least two matched centroid samples".into());
    }
    let n = heights.len() as f64;
    let mean_h = heights.iter().sum::<f64>() / n;
    let sxx = heights.iter().map(|h| (h - mean_h).powi(2)).sum::<f64>();
    if !sxx.is_finite() || sxx <= 0.0 {
        return Err("degenerate centroid heights for detrending".into());
    }
    let mut out = vec![[0.0; 2]; heights.len()];
    for axis in 0..2 {
        let mean_c = centroids.iter().map(|c| c[axis]).sum::<f64>() / n;
        let sxy = heights
            .iter()
            .zip(centroids)
            .map(|(h, c)| (h - mean_h) * (c[axis] - mean_c))
            .sum::<f64>();
        let slope = sxy / sxx;
        for (i, (h, c)) in heights.iter().zip(centroids).enumerate() {
            out[i][axis] = c[axis] - (mean_c + slope * (h - mean_h));
        }
    }
    Ok(out)
}

fn select_axis(
    strands: &[Vec<V3>; 2],
    coordinates: &[V3],
    settings: &HelicalSettings,
) -> Result<V3, String> {
    match &settings.axis {
        HelicalAxisChoice::Pca => pca_axis(coordinates),
        HelicalAxisChoice::RawAnisotropy => {
            raw_anisotropy_axis(strands, settings.raster, &settings.raw_axis_search)
        }
        HelicalAxisChoice::CenteredAnisotropy => {
            centered_anisotropy_axis(strands, settings.raster, &settings.raw_axis_search)
        }
    }
}

/// Numerically maximize Theorem 5's stated objective with raw moments.
///
/// `E(ell) = integral ((Qxx-Qyy)^2 + 4 Qxy^2) dh`.
///
/// `Q` comes from raw moments of actual tube-plane intersections. The
/// objective is intentionally not normalized and no phase-rotation score
/// is substituted. The returned axis has a deterministic sign only; `ell`
/// and `-ell` are equivalent height directions.
pub fn raw_anisotropy_axis(
    strands: &[Vec<V3>; 2],
    raster: RasterSettings,
    search: &RawAxisSearchSettings,
) -> Result<V3, String> {
    anisotropy_axis_with_basis(strands, raster, search, MomentBasis::Raw)
}

/// Numerically maximize the same Theorem-5 objective on central moments.
///
/// This is the translation-invariant form the paper's Euclidean-invariance
/// claim requires. It is exposed separately from [`raw_anisotropy_axis`]
/// so the two axes can be compared rather than silently conflated.
pub fn centered_anisotropy_axis(
    strands: &[Vec<V3>; 2],
    raster: RasterSettings,
    search: &RawAxisSearchSettings,
) -> Result<V3, String> {
    anisotropy_axis_with_basis(strands, raster, search, MomentBasis::Central)
}

fn anisotropy_axis_with_basis(
    strands: &[Vec<V3>; 2],
    raster: RasterSettings,
    search: &RawAxisSearchSettings,
    basis: MomentBasis,
) -> Result<V3, String> {
    validate_raw_search(search)?;
    if strands.iter().any(|s| s.len() < 2) {
        return Err("anisotropy axis needs at least two points per strand".into());
    }
    let mut best: Option<(f64, V3)> = None;
    // PCA is an admissible candidate as well as a practical baseline.
    // Including it means this bounded numerical search never returns a
    // lower objective merely because the Fibonacci grid missed it.
    let coordinates: Vec<V3> = strands.iter().flatten().copied().collect();
    let pca = pca_axis(&coordinates)?;
    let pca_score = anisotropy_energy(strands, pca, raster, search.evaluation_slices, basis)?;
    choose_axis(&mut best, pca_score, pca);
    for candidate in fibonacci_directions(search.candidate_directions) {
        let score = anisotropy_energy(strands, candidate, raster, search.evaluation_slices, basis)?;
        choose_axis(&mut best, score, candidate);
    }
    let (mut best_score, mut best_axis) = best.ok_or("no anisotropy axis candidate")?;
    let mut step = search.initial_step;
    for _ in 0..search.refinement_rounds {
        for direction in fibonacci_directions(search.refinement_directions) {
            let candidate = normalize([
                best_axis[0] + step * direction[0],
                best_axis[1] + step * direction[1],
                best_axis[2] + step * direction[2],
            ])?;
            let score =
                anisotropy_energy(strands, candidate, raster, search.evaluation_slices, basis)?;
            if score > best_score {
                best_score = score;
                best_axis = candidate;
            }
        }
        step *= 0.5;
    }
    Ok(canonical_axis_sign(best_axis))
}

/// Exposed for validation: evaluate the exact raw objective for a chosen
/// axis without running the final profile calculation.
pub fn raw_anisotropy_energy(
    strands: &[Vec<V3>; 2],
    axis: V3,
    raster: RasterSettings,
    slices: usize,
) -> Result<f64, String> {
    anisotropy_energy(strands, axis, raster, slices, MomentBasis::Raw)
}

/// Exposed for validation: evaluate the translation-invariant objective.
pub fn centered_anisotropy_energy(
    strands: &[Vec<V3>; 2],
    axis: V3,
    raster: RasterSettings,
    slices: usize,
) -> Result<f64, String> {
    anisotropy_energy(strands, axis, raster, slices, MomentBasis::Central)
}

fn anisotropy_energy(
    strands: &[Vec<V3>; 2],
    axis: V3,
    raster: RasterSettings,
    slices: usize,
    basis: MomentBasis,
) -> Result<f64, String> {
    if slices < 2 {
        return Err("anisotropy energy needs at least two slices".into());
    }
    let axis = normalize(axis)?;
    let frame = transverse_frame(axis)?;
    let coordinates: Vec<V3> = strands.iter().flatten().copied().collect();
    let heights = project_heights(&coordinates, axis);
    let min_h = heights.iter().copied().fold(f64::INFINITY, f64::min) - raster.tube_radius;
    let max_h = heights.iter().copied().fold(f64::NEG_INFINITY, f64::max) + raster.tube_radius;
    if !min_h.is_finite() || !max_h.is_finite() || max_h <= min_h {
        return Err("degenerate tube span for anisotropy axis".into());
    }
    let slicer = TubeSlicer::new([&strands[0], &strands[1]], axis, frame.0, frame.1, raster)?;
    let mut hs = Vec::new();
    let mut energy = Vec::new();
    for i in 0..slices {
        let h = min_h + (i as f64 + 0.5) * (max_h - min_h) / slices as f64;
        let section = slicer.section(h)?;
        let Some(q) = section.aggregate() else {
            continue;
        };
        let moments = match basis {
            MomentBasis::Raw => Some([q.qxx, q.qyy, q.qxy]),
            MomentBasis::Central => q.central_second_moments(),
        };
        let Some([qxx, qyy, qxy]) = moments else {
            continue;
        };
        hs.push(h);
        energy.push((qxx - qyy).powi(2) + 4.0 * qxy * qxy);
    }
    if hs.len() < 2 {
        return Err("fewer than two non-empty anisotropy sections".into());
    }
    trapz(&hs, &energy)
}

fn validate_raw_search(search: &RawAxisSearchSettings) -> Result<(), String> {
    if search.candidate_directions < 2 || search.refinement_directions < 2 {
        return Err("raw axis search needs at least two directions per stage".into());
    }
    if search.evaluation_slices < 2 {
        return Err("raw axis search needs at least two evaluation slices".into());
    }
    if !search.initial_step.is_finite() || search.initial_step <= 0.0 {
        return Err("raw axis initial_step must be finite and positive".into());
    }
    Ok(())
}

fn choose_axis(best: &mut Option<(f64, V3)>, score: f64, axis: V3) {
    if !score.is_finite() {
        return;
    }
    let canonical = canonical_axis_sign(axis);
    if best.is_none_or(|(current, current_axis)| {
        score > current + 1e-12
            || ((score - current).abs() <= 1e-12
                && lexicographically_before(canonical, current_axis))
    }) {
        *best = Some((score, canonical));
    }
}

fn fibonacci_directions(n: usize) -> Vec<V3> {
    (0..n)
        .map(|i| {
            let z = 1.0 - 2.0 * (i as f64 + 0.5) / n as f64;
            let radius = (1.0 - z * z).max(0.0).sqrt();
            let phi = i as f64 * 2.399_963_229_728_653;
            [radius * phi.cos(), radius * phi.sin(), z]
        })
        .collect()
}

fn normalize(v: V3) -> Result<V3, String> {
    let norm = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    if !norm.is_finite() || norm <= 1e-12 {
        return Err("degenerate raw axis candidate".into());
    }
    Ok([v[0] / norm, v[1] / norm, v[2] / norm])
}

fn canonical_axis_sign(mut axis: V3) -> V3 {
    let mut pivot = 0;
    for i in 1..3 {
        if axis[i].abs() > axis[pivot].abs() {
            pivot = i;
        }
    }
    if axis[pivot] < 0.0 {
        axis = [-axis[0], -axis[1], -axis[2]];
    }
    axis
}

fn lexicographically_before(left: V3, right: V3) -> bool {
    for i in 0..3 {
        let ordering = left[i].total_cmp(&right[i]);
        if !ordering.is_eq() {
            return ordering.is_lt();
        }
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::{Duplex, Nucleotide};

    fn ideal_duplex() -> Duplex {
        let mut nucleotides = Vec::new();
        for i in 0..21 {
            let t = i as f64 / 10.5 * 2.0 * std::f64::consts::PI;
            for strand in 0..2 {
                let a = t + strand as f64 * std::f64::consts::PI;
                nucleotides.push(Nucleotide {
                    chain_id: if strand == 0 { "A".into() } else { "B".into() },
                    strand_index: strand,
                    residue_id: i as i64,
                    insertion_code: None,
                    component_id: "DA".into(),
                    coordinate: [7.0 * a.cos(), 7.0 * a.sin(), i as f64 * 3.4],
                    b_factor: None,
                });
            }
        }
        Duplex {
            entry_id: "IDEAL".into(),
            chain_ids: ["A".into(), "B".into()],
            nucleotides,
        }
    }

    #[test]
    fn paper_sections_recover_two_components_and_helical_phase() {
        let profile = analyze_helical(
            &ideal_duplex(),
            &HelicalSettings {
                requested_slices: 80,
                raster: RasterSettings {
                    tube_radius: 0.5,
                    cell_size: 0.2,
                    ..Default::default()
                },
                ..Default::default()
            },
        )
        .unwrap();
        assert!(profile.slices.iter().any(|s| s.components.len() == 2));
        assert!(
            (profile.twist_turns - 2.0).abs() < 0.5,
            "twist={}",
            profile.twist_turns
        );
    }

    #[test]
    fn raw_theorem5_search_uses_tube_sections_and_beats_pca_baseline() {
        let duplex = ideal_duplex();
        let mut strands = [Vec::new(), Vec::new()];
        for nucleotide in &duplex.nucleotides {
            strands[nucleotide.strand_index].push(nucleotide.coordinate);
        }
        let coords: Vec<V3> = strands.iter().flatten().copied().collect();
        let pca = pca_axis(&coords).unwrap();
        let raster = RasterSettings {
            tube_radius: 0.5,
            cell_size: 0.5,
            ..Default::default()
        };
        let pca_energy = raw_anisotropy_energy(&strands, pca, raster, 12).unwrap();
        let axis = raw_anisotropy_axis(
            &strands,
            raster,
            &RawAxisSearchSettings {
                candidate_directions: 12,
                refinement_rounds: 1,
                refinement_directions: 8,
                evaluation_slices: 12,
                initial_step: 0.1,
            },
        )
        .unwrap();
        let energy = raw_anisotropy_energy(&strands, axis, raster, 12).unwrap();
        assert!(energy >= pca_energy - 1e-9, "raw={energy} pca={pca_energy}");
        let profile = analyze_helical(
            &duplex,
            &HelicalSettings {
                requested_slices: 24,
                axis: HelicalAxisChoice::RawAnisotropy,
                raw_axis_search: RawAxisSearchSettings {
                    candidate_directions: 12,
                    refinement_rounds: 1,
                    refinement_directions: 8,
                    evaluation_slices: 12,
                    initial_step: 0.1,
                },
                raster,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(matches!(
            profile.axis_choice,
            HelicalAxisChoice::RawAnisotropy
        ));
        assert!(profile.axis.iter().all(|x| x.is_finite()));
    }

    #[test]
    fn explicit_residue_assignments_extract_slice_and_component_provenance() {
        let profile = analyze_helical(
            &ideal_duplex(),
            &HelicalSettings {
                requested_slices: 24,
                raster: RasterSettings {
                    tube_radius: 0.5,
                    cell_size: 0.25,
                    ..Default::default()
                },
                ..Default::default()
            },
        )
        .unwrap();
        let node = profile.lineage.nodes.first().expect("lineage node");
        let aggregate_assignment = ShtResidueAssignment::new(
            crate::sht::sequence::ResidueKey::new("A", 1, None),
            node.slice_index,
            None,
            None,
        );
        let component_assignment = ShtResidueAssignment::new(
            crate::sht::sequence::ResidueKey::new("A", 2, None),
            node.slice_index,
            Some(node.component_index),
            Some(node.id),
        );
        let rows = profile
            .geometry_residues_from_assignments(&[aggregate_assignment, component_assignment])
            .unwrap();
        assert_eq!(rows.len(), 2);
        assert_eq!(
            rows[0].sht_source,
            Some(ShtComponentRef::new(node.slice_index, None, None))
        );
        assert_eq!(
            rows[1].sht_source,
            Some(ShtComponentRef::new(
                node.slice_index,
                Some(node.component_index),
                Some(node.id),
            ))
        );
        assert_eq!(rows[0].height, rows[1].height);
    }

    fn translated(duplex: &Duplex, offset: V3) -> Duplex {
        let mut moved = duplex.clone();
        for nucleotide in &mut moved.nucleotides {
            for (axis, delta) in offset.iter().enumerate() {
                nucleotide.coordinate[axis] += *delta;
            }
        }
        moved
    }

    fn strands_of(duplex: &Duplex) -> [Vec<V3>; 2] {
        let mut strands = [Vec::new(), Vec::new()];
        for nucleotide in &duplex.nucleotides {
            strands[nucleotide.strand_index].push(nucleotide.coordinate);
        }
        strands
    }

    /// A steep coiled duplex: the centerline winds once around a circle
    /// of radius 9 Å while rising far enough that PCA picks the rise
    /// direction as the height axis.
    fn coiled_duplex(offset: V3) -> Duplex {
        let n = 90;
        let mut nucleotides = Vec::new();
        for i in 0..n {
            let phi = i as f64 / (n as f64 - 1.0) * 2.0 * std::f64::consts::PI;
            let center = [
                9.0 * phi.cos() + offset[0],
                9.0 * phi.sin() + offset[1],
                20.0 * phi + offset[2],
            ];
            for strand in 0..2 {
                let a = 7.0 * phi + strand as f64 * std::f64::consts::PI;
                nucleotides.push(Nucleotide {
                    chain_id: if strand == 0 { "A".into() } else { "B".into() },
                    strand_index: strand,
                    residue_id: i as i64,
                    insertion_code: None,
                    component_id: "DA".into(),
                    coordinate: [
                        center[0] + 1.6 * a.cos(),
                        center[1] + 1.6 * a.sin(),
                        center[2],
                    ],
                    b_factor: None,
                });
            }
        }
        Duplex {
            entry_id: "COIL".into(),
            chain_ids: ["A".into(), "B".into()],
            nucleotides,
        }
    }

    #[test]
    fn reported_twist_is_translation_invariant_while_raw_twist_is_not() {
        let duplex = ideal_duplex();
        let settings = HelicalSettings {
            requested_slices: 64,
            raster: RasterSettings {
                tube_radius: 0.5,
                cell_size: 0.2,
                ..Default::default()
            },
            ..Default::default()
        };
        let base = analyze_helical(&duplex, &settings).unwrap();
        let moved = translated(&duplex, [137.0, -81.0, 63.0]);
        let shifted = analyze_helical(&moved, &settings).unwrap();
        assert!(
            (base.twist_turns - shifted.twist_turns).abs() < 1e-6,
            "central twist moved: {} -> {}",
            base.twist_turns,
            shifted.twist_turns
        );
        assert!(
            (base.twist_turns_raw - shifted.twist_turns_raw).abs() > 0.05,
            "raw twist unexpectedly invariant: {} -> {}",
            base.twist_turns_raw,
            shifted.twist_turns_raw
        );
    }

    #[test]
    fn projected_axis_winding_uses_a_translation_invariant_center() {
        let settings = HelicalSettings {
            requested_slices: 120,
            raster: RasterSettings {
                tube_radius: 1.0,
                cell_size: 0.25,
                ..Default::default()
            },
            ..Default::default()
        };
        let base = analyze_helical(&coiled_duplex([0.0, 0.0, 0.0]), &settings).unwrap();
        let moved = analyze_helical(&coiled_duplex([240.0, -170.0, 95.0]), &settings).unwrap();
        assert!(
            (base.axis_winding_turns - 1.0).abs() < 0.35,
            "base winding={}",
            base.axis_winding_turns
        );
        assert!(
            (base.axis_winding_turns - moved.axis_winding_turns).abs() < 0.02,
            "winding moved: {} -> {}",
            base.axis_winding_turns,
            moved.axis_winding_turns
        );
    }

    #[test]
    fn centered_anisotropy_objective_and_axis_are_translation_invariant() {
        let duplex = ideal_duplex();
        let strands = strands_of(&duplex);
        let moved = strands_of(&translated(&duplex, [83.0, 41.0, -29.0]));
        let raster = RasterSettings {
            tube_radius: 0.5,
            cell_size: 0.5,
            ..Default::default()
        };
        let probe = normalize([0.2, 0.3, 0.93]).unwrap();
        let raw_base = raw_anisotropy_energy(&strands, probe, raster, 40).unwrap();
        let raw_moved = raw_anisotropy_energy(&moved, probe, raster, 40).unwrap();
        assert!(
            (raw_base - raw_moved).abs() > 1e-6 * raw_base.abs().max(1.0),
            "raw objective unexpectedly invariant: {raw_base} vs {raw_moved}"
        );
        let centered_base = centered_anisotropy_energy(&strands, probe, raster, 40).unwrap();
        let centered_moved = centered_anisotropy_energy(&moved, probe, raster, 40).unwrap();
        assert!(
            (centered_base - centered_moved).abs() <= 1e-9 * centered_base.abs().max(1.0),
            "centered objective moved: {centered_base} vs {centered_moved}"
        );

        let search = RawAxisSearchSettings {
            candidate_directions: 24,
            refinement_rounds: 2,
            refinement_directions: 12,
            evaluation_slices: 32,
            initial_step: 0.1,
        };
        let axis = centered_anisotropy_axis(&strands, raster, &search).unwrap();
        let moved_axis = centered_anisotropy_axis(&moved, raster, &search).unwrap();
        let alignment: f64 = (0..3).map(|i| axis[i] * moved_axis[i]).sum();
        assert!(
            alignment > 0.999,
            "centered axis should not move with translation: {axis:?} vs {moved_axis:?}"
        );
    }
}
