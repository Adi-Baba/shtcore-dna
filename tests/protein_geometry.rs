//! Analytic polypeptide-backbone fixtures through the paper tube rasterizer.
//!
//! These are intentionally generated coordinates, not deposited protein
//! structures. Each test pins one geometry-only contract of the engine on
//! helical backbone shapes: single-chain alpha-helix section topology and
//! turn count, two-chain coiled-coil multipass sections, mirror behavior,
//! and rigid-motion stability. No twist is asserted in DNA units, no
//! sequence energetics is involved, and no biological claim is made.
use shtdna::geom::axis::pca_axis;
use shtdna::geom::vec3::{V3, dot};
use shtdna::io::{Duplex, Nucleotide};
use shtdna::sht::frame::transverse_frame;
use shtdna::sht::geometry::{
    AlphaHelixParams, CoiledCoilParams, alpha_helix, centerline, coiled_coil, mirror_trace,
    mirror_x, parallel_transport_phase_slope, signed_axis_pitch,
};
use shtdna::sht::helical::{HelicalSettings, analyze_helical};
use shtdna::sht::tube::{RasterSettings, TubeSlicer};

const TAU: f64 = 2.0 * std::f64::consts::PI;

/// Total signed azimuthal advance of a trace about the z-axis, in turns.
fn winding_turns(points: &[V3]) -> f64 {
    let mut total = 0.0;
    for window in points.windows(2) {
        let (a, b) = (window[0], window[1]);
        let cross = a[0] * b[1] - a[1] * b[0];
        let dot = a[0] * b[0] + a[1] * b[1];
        total += cross.atan2(dot);
    }
    total / TAU
}

fn coil_duplex(entry_id: &str, chains: [Vec<V3>; 2]) -> Duplex {
    let mut nucleotides = Vec::with_capacity(chains[0].len() + chains[1].len());
    for (strand_index, chain) in chains.iter().enumerate() {
        for (residue_id, coordinate) in chain.iter().copied().enumerate() {
            nucleotides.push(Nucleotide {
                chain_id: if strand_index == 0 {
                    "A".into()
                } else {
                    "B".into()
                },
                strand_index,
                residue_id: residue_id as i64,
                insertion_code: None,
                // Cα-trace analogue label: the analyze path is
                // backbone-geometry only and never reads this field.
                component_id: "CA".into(),
                coordinate,
                b_factor: None,
            });
        }
    }
    Duplex {
        entry_id: entry_id.into(),
        chain_ids: ["A".into(), "B".into()],
        nucleotides,
    }
}

fn protein_settings(slices: usize, tube_radius: f64, cell_size: f64) -> HelicalSettings {
    HelicalSettings {
        requested_slices: slices,
        raster: RasterSettings {
            tube_radius,
            cell_size,
            ..Default::default()
        },
        ..Default::default()
    }
}

#[test]
fn alpha_helix_completes_ten_right_handed_turns() {
    // 37 samples span 36 intervals at 3.6 residues/turn: exactly ten turns.
    let helix = alpha_helix(AlphaHelixParams::default()).unwrap();
    let turns = winding_turns(&helix);
    assert!(
        (turns - 10.0).abs() < 1e-9,
        "canonical helix must complete ten turns, got {turns}"
    );
}

#[test]
fn alpha_helix_mirror_reverses_winding_sign_exactly() {
    let helix = alpha_helix(AlphaHelixParams::default()).unwrap();
    let mirrored = mirror_trace(&helix);
    let forward = winding_turns(&helix);
    let backward = winding_turns(&mirrored);
    assert!(
        (forward + backward).abs() < 1e-9,
        "mirror must reverse winding exactly: {forward} vs {backward}"
    );
    assert!(backward < 0.0);
}

#[test]
fn alpha_helix_single_tube_section_is_k1_with_expected_area() {
    let helix = alpha_helix(AlphaHelixParams::default()).unwrap();
    let axis = pca_axis(&helix).unwrap();
    let (u, v) = transverse_frame(axis).unwrap();
    // The two-strand slicer API is fed the same trace twice. The union of a
    // tube with itself is the tube, so K(h) = 1 is the single-chain contract.
    let slicer = TubeSlicer::new(
        [&helix[..], &helix[..]],
        axis,
        u,
        v,
        RasterSettings {
            tube_radius: 1.0,
            cell_size: 0.1,
            ..Default::default()
        },
    )
    .unwrap();
    // The helix tangent is tilted from the axis, so the analytic section is
    // the oblique ellipse π·r0²/cos α, strictly larger than the perpendicular
    // disk π·r0². cos α is the axial fraction of one residue step.
    let params = AlphaHelixParams::default();
    let transverse_step = params.radius * TAU / params.residues_per_turn;
    let cos_alpha = params.rise_per_residue / (params.rise_per_residue.hypot(transverse_step));
    let expected_area = std::f64::consts::PI / cos_alpha;
    let heights: Vec<f64> = helix.iter().map(|p| dot(*p, axis)).collect();
    let lo = heights.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = heights.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    for k in 0..7 {
        let height = lo + (0.25 + 0.5 * k as f64 / 7.0) * (hi - lo);
        let section = slicer.section(height).unwrap();
        assert_eq!(
            section.components.len(),
            1,
            "single tube graph over its axis must meet every interior plane once"
        );
        let area = section.components[0].area;
        assert!(
            area > std::f64::consts::PI,
            "oblique tube section must exceed the perpendicular disk, got {area}"
        );
        assert!(
            ((area - expected_area) / expected_area).abs() < 0.25,
            "tube section must approximate the oblique ellipse {expected_area}, got {area}"
        );
    }
}

#[test]
fn coiled_coil_exposes_two_chain_multipass_sections() {
    let coil = coiled_coil(CoiledCoilParams::default()).unwrap();
    let profile = analyze_helical(
        &coil_duplex("COILED_COIL", coil),
        &protein_settings(40, 1.0, 0.35),
    )
    .unwrap();
    let maximum_k = profile
        .slices
        .iter()
        .map(|slice| slice.components.len())
        .max()
        .unwrap_or(0);
    assert!(
        maximum_k >= 3,
        "wound two-chain coil must expose multipass sections, max K={maximum_k}"
    );
    assert!(profile.lineage.nodes.len() >= profile.slices.len());
}

#[test]
fn coiled_coil_mirror_preserves_multipass_class() {
    let coil = coiled_coil(CoiledCoilParams::default()).unwrap();
    let settings = protein_settings(40, 1.0, 0.35);
    let maximum_k = analyze_helical(&coil_duplex("COILED_COIL", coil.clone()), &settings)
        .unwrap()
        .slices
        .iter()
        .map(|slice| slice.components.len())
        .max()
        .unwrap_or(0);
    let mirrored_maximum_k = analyze_helical(
        &coil_duplex("COILED_COIL_MIRROR", mirror_x(&coil)),
        &settings,
    )
    .unwrap()
    .slices
    .iter()
    .map(|slice| slice.components.len())
    .max()
    .unwrap_or(0);
    assert!(maximum_k >= 3 && mirrored_maximum_k >= 3);
    assert_eq!(
        maximum_k, mirrored_maximum_k,
        "mirror is an isometry: multipass peak must be preserved"
    );
}

#[test]
fn coiled_coil_separates_superhelix_from_local_handedness() {
    // Natural combination: left-handed superhelix of right-handed helices.
    let coil = coiled_coil(CoiledCoilParams::default()).unwrap();
    let pitch = signed_axis_pitch(&centerline(&coil).unwrap()).unwrap();
    assert!(
        pitch < 0.0,
        "default coil superhelix must be left-handed, got {pitch}"
    );
    let slope = parallel_transport_phase_slope(&coil).unwrap();
    assert!(
        (slope - 1.0 / 3.6).abs() < 0.05,
        "local phase slope must recover the 3.6-residue helical class, got {slope}"
    );
    let mirrored = mirror_x(&coil);
    let mirrored_pitch = signed_axis_pitch(&centerline(&mirrored).unwrap()).unwrap();
    assert!(
        (pitch + mirrored_pitch).abs() < 1e-6,
        "mirror must reverse superhelix pitch: {pitch} vs {mirrored_pitch}"
    );
}

#[test]
fn coiled_coil_is_stable_under_rigid_rotation() {
    fn rotate_y(point: V3, angle: f64) -> V3 {
        [
            angle.cos() * point[0] + angle.sin() * point[2],
            point[1],
            -angle.sin() * point[0] + angle.cos() * point[2],
        ]
    }
    let coil = coiled_coil(CoiledCoilParams::default()).unwrap();
    let settings = protein_settings(40, 1.0, 0.35);
    let original = analyze_helical(&coil_duplex("COILED_COIL", coil.clone()), &settings).unwrap();
    let rotated_chains =
        std::array::from_fn(|i| coil[i].iter().map(|p| rotate_y(*p, 0.5)).collect());
    let rotated = analyze_helical(
        &coil_duplex("COILED_COIL_ROTATED", rotated_chains),
        &settings,
    )
    .unwrap();
    assert_eq!(original.slices.len(), rotated.slices.len());
    let peak = |slices: &[shtdna::sht::helical::HelicalSlice]| {
        slices
            .iter()
            .map(|slice| slice.components.len())
            .max()
            .unwrap_or(0)
    };
    assert_eq!(peak(&original.slices), peak(&rotated.slices));
}
