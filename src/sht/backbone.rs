//! Ordered Cα backbone traces and tube-section profiles for protein
//! geometry controls.
//!
//! This module feeds real deposited or predicted backbones through the same
//! paper tube-section rasterizer used for DNA duplexes, without touching the
//! DNA layers: no base pairing, no nearest-neighbour energetics, and no twist
//! reported in DNA units. The only reported observables are section topology
//! `K(h)`, section area, and the PCA axis. One or two ordered Cα traces are
//! supported; a single trace is fed to the two-strand slicer twice, which is
//! exactly the same union as the single tube.

use super::frame::transverse_frame;
use super::lineage::{LineageGraph, LineageSettings, track_sections};
use super::tube::{RasterSettings, TubeSection, TubeSlicer};
use crate::geom::axis::pca_axis;
use crate::geom::vec3::{V3, dot};
use crate::io::protein::ProteinAtom;

/// Ordered Cα trace for one label chain.
///
/// Residues are ordered by `(residue_id, insertion_code)`. A duplicate Cα for
/// one residue key fails closed rather than silently keeping one conformer.
/// One ordered Cα residue with its author identity.
#[derive(Clone, Debug)]
pub struct CaResidue {
    pub residue_id: i64,
    pub insertion_code: Option<String>,
    pub coordinate: V3,
}

/// Ordered keyed Cα residues for one label chain.
///
/// Residues are ordered by `(residue_id, insertion_code)`. A duplicate Cα for
/// one residue key fails closed rather than silently keeping one conformer.
pub fn ca_residues(atoms: &[ProteinAtom], chain: &str) -> Result<Vec<CaResidue>, String> {
    let mut residues: Vec<CaResidue> = atoms
        .iter()
        .filter(|atom| atom.chain_id == chain && atom.atom_id == "CA")
        .map(|atom| CaResidue {
            residue_id: atom.residue_id,
            insertion_code: atom.insertion_code.clone(),
            coordinate: atom.coordinate,
        })
        .collect();
    if residues.len() < 2 {
        return Err(format!("chain {chain} has fewer than two Cα atoms"));
    }
    residues.sort_by(|left, right| {
        left.residue_id
            .cmp(&right.residue_id)
            .then(left.insertion_code.cmp(&right.insertion_code))
    });
    for window in residues.windows(2) {
        if window[0].residue_id == window[1].residue_id
            && window[0].insertion_code == window[1].insertion_code
        {
            return Err(format!("duplicate Cα for one residue key on chain {chain}"));
        }
    }
    Ok(residues)
}

/// Ordered Cα trace for one label chain.
///
/// Residues are ordered by `(residue_id, insertion_code)`. A duplicate Cα for
/// one residue key fails closed rather than silently keeping one conformer.
pub fn ca_trace(atoms: &[ProteinAtom], chain: &str) -> Result<Vec<V3>, String> {
    Ok(ca_residues(atoms, chain)?
        .into_iter()
        .map(|residue| residue.coordinate)
        .collect())
}

/// One transverse tube section of a backbone profile.
#[derive(Clone, Copy, Debug)]
pub struct BackboneSection {
    pub height: f64,
    pub components: usize,
    pub area: f64,
}

/// Tube-section profile of one or two ordered Cα traces.
#[derive(Clone, Debug)]
pub struct BackboneProfile {
    pub sections: Vec<BackboneSection>,
    pub axis: V3,
    /// Maximum component count over all sections.
    pub max_k: usize,
    /// Maximum component count over the interior half (end-cap trimmed).
    pub interior_max_k: usize,
    /// Fraction of interior sections with more threads than input traces.
    pub interior_multipass_fraction: f64,
}

/// Raster settings for backbone profiling.
#[derive(Clone, Copy, Debug)]
pub struct BackboneSettings {
    pub slices: usize,
    pub tube_radius: f64,
    pub cell_size: f64,
    pub max_cells: usize,
}

impl Default for BackboneSettings {
    fn default() -> Self {
        Self {
            slices: 64,
            tube_radius: 1.0,
            cell_size: 0.5,
            max_cells: 2_000_000,
        }
    }
}

/// Raw tube sections, lineage graph, and PCA axis for backbone traces.
///
/// This is the shared worker behind `backbone_profile` and thread-phase
/// classification: one raster pass whose sections feed both the K summary
/// and the per-component phase join.
pub struct BackboneSections {
    pub sections: Vec<TubeSection>,
    pub graph: LineageGraph,
    pub axis: V3,
}

/// Rasterize one or two ordered Cα traces and track their components.
pub fn section_backbone(
    traces: &[Vec<V3>],
    settings: &BackboneSettings,
) -> Result<BackboneSections, String> {
    if traces.len() != 1 && traces.len() != 2 {
        return Err("backbone profiling supports one or two ordered Cα traces".into());
    }
    if settings.slices < 2 {
        return Err("backbone profiling needs at least two slices".into());
    }
    for trace in traces {
        if trace.len() < 2 {
            return Err("each Cα trace needs at least two ordered atoms".into());
        }
    }
    let points: Vec<V3> = traces.iter().flatten().copied().collect();
    let axis = pca_axis(&points)?;
    let (u, v) = transverse_frame(axis)?;
    let first: &[V3] = &traces[0];
    let second: &[V3] = if traces.len() == 2 {
        &traces[1]
    } else {
        &traces[0]
    };
    let slicer = TubeSlicer::new(
        [first, second],
        axis,
        u,
        v,
        RasterSettings {
            tube_radius: settings.tube_radius,
            cell_size: settings.cell_size,
            max_cells: settings.max_cells,
        },
    )?;
    let heights: Vec<f64> = points.iter().map(|point| dot(*point, axis)).collect();
    let lo = heights.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = heights.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let mut sections = Vec::with_capacity(settings.slices);
    for index in 0..settings.slices {
        let height = lo + (index as f64 + 0.5) / settings.slices as f64 * (hi - lo);
        sections.push(slicer.section(height)?);
    }
    let graph = track_sections(&sections, LineageSettings::default())?;
    Ok(BackboneSections {
        sections,
        graph,
        axis,
    })
}

/// Profile one or two ordered Cα traces through the tube rasterizer.
///
/// Multipass means more simultaneous threads than input traces: a single
/// chain winding back across its own axis, or two chains meeting multiple
/// turns in projection.
pub fn backbone_profile(
    traces: &[Vec<V3>],
    settings: &BackboneSettings,
) -> Result<BackboneProfile, String> {
    if traces.len() != 1 && traces.len() != 2 {
        return Err("backbone profiling supports one or two ordered Cα traces".into());
    }
    if settings.slices < 2 {
        return Err("backbone profiling needs at least two slices".into());
    }
    for trace in traces {
        if trace.len() < 2 {
            return Err("each Cα trace needs at least two ordered atoms".into());
        }
    }
    let worked = section_backbone(traces, settings)?;
    let sections: Vec<BackboneSection> = worked
        .sections
        .iter()
        .map(|section| BackboneSection {
            height: section.height,
            components: section.components.len(),
            area: section.components.iter().map(|c| c.area).sum(),
        })
        .collect();
    let axis = worked.axis;
    let max_k = sections
        .iter()
        .map(|section| section.components)
        .max()
        .unwrap_or(0);
    let interior = &sections[sections.len() / 4..sections.len() * 3 / 4];
    let interior_max_k = interior
        .iter()
        .map(|section| section.components)
        .max()
        .unwrap_or(0);
    let multipass = interior
        .iter()
        .filter(|section| section.components > traces.len())
        .count();
    let interior_len = interior.len();
    Ok(BackboneProfile {
        sections,
        axis,
        max_k,
        interior_max_k,
        interior_multipass_fraction: multipass as f64 / interior_len as f64,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn atom(chain: &str, residue: i64, coordinate: V3) -> ProteinAtom {
        ProteinAtom {
            chain_id: chain.into(),
            entity_id: None,
            residue_id: residue,
            insertion_code: None,
            component_id: "ALA".into(),
            atom_id: "CA".into(),
            element: None,
            coordinate,
            occupancy: None,
            b_factor: None,
        }
    }

    #[test]
    fn single_chain_orders_by_residue_and_rejects_duplicates() {
        let atoms = vec![
            atom("A", 3, [0.0, 0.0, 7.6]),
            atom("A", 1, [0.0, 0.0, 0.0]),
            atom("A", 2, [0.0, 0.0, 3.8]),
            atom("B", 1, [9.0, 9.0, 9.0]),
        ];
        let trace = ca_trace(&atoms, "A").unwrap();
        assert_eq!(trace.len(), 3);
        assert_eq!(trace[0], [0.0, 0.0, 0.0]);
        let mut duplicated = atoms.clone();
        duplicated.push(atom("A", 2, [1.0, 1.0, 3.8]));
        assert!(ca_trace(&duplicated, "A").is_err());
        assert!(ca_trace(&atoms, "Z").is_err());
    }

    #[test]
    fn straight_trace_stays_two_thread_free() {
        let trace: Vec<V3> = (0..8).map(|i| [0.0, 0.0, i as f64 * 3.8]).collect();
        let profile = backbone_profile(
            &[trace],
            &BackboneSettings {
                slices: 16,
                tube_radius: 1.0,
                cell_size: 0.25,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(profile.sections.iter().all(|s| s.components == 1));
        assert_eq!(profile.max_k, 1);
        assert_eq!(profile.interior_multipass_fraction, 0.0);
    }

    #[test]
    fn two_parallel_traces_stay_two_threaded() {
        let first: Vec<V3> = (0..8).map(|i| [-2.5, 0.0, i as f64 * 3.8]).collect();
        let second: Vec<V3> = (0..8).map(|i| [2.5, 0.0, i as f64 * 3.8]).collect();
        let profile = backbone_profile(
            &[first, second],
            &BackboneSettings {
                slices: 16,
                tube_radius: 1.0,
                cell_size: 0.25,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(profile.sections.iter().all(|s| s.components == 2));
        assert_eq!(profile.max_k, 2);
        assert_eq!(profile.interior_multipass_fraction, 0.0);
    }

    #[test]
    fn trace_count_and_slice_gates_fail_closed() {
        let trace: Vec<V3> = (0..8).map(|i| [0.0, 0.0, i as f64 * 3.8]).collect();
        assert!(backbone_profile(&[], &BackboneSettings::default()).is_err());
        assert!(
            backbone_profile(
                &[trace.clone(), trace.clone(), trace.clone()],
                &BackboneSettings::default()
            )
            .is_err()
        );
        assert!(
            backbone_profile(
                &[trace],
                &BackboneSettings {
                    slices: 1,
                    ..Default::default()
                }
            )
            .is_err()
        );
    }
}
