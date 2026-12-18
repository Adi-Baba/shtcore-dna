//! Analytic fixtures for the paper tube-section model.
//!
//! These are intentionally generated coordinates, not hand-picked PDB
//! structures.  Each fixture pins one observable contract of the engine:
//! ordinary helical twist, topological component events, multi-pass
//! superhelical sections, and rigid-motion stability of wrapped geometry.
use shtdna::geom::vec3::{V3, normalize, sub};
use shtdna::io::{Duplex, Nucleotide};
use shtdna::sht::geometry::{
    SuperhelixHandedness, a_dna, b_dna, centerline, kinked_duplex, mirror_x, superhelix,
    superhelix_with_local_handedness, z_dna,
};
use shtdna::sht::helical::{HelicalProfile, HelicalSettings, analyze_helical};
use shtdna::sht::lineage::ComponentEventKind;
use shtdna::sht::tube::RasterSettings;
use shtdna::sht::writhe::{edge_vector_writhe, indicatrix_homotopy, indicatrix_homotopy_schedule};

const TAU: f64 = 2.0 * std::f64::consts::PI;

fn duplex(entry_id: &str, strands: [Vec<V3>; 2]) -> Duplex {
    let mut nucleotides = Vec::with_capacity(strands[0].len() + strands[1].len());
    for (strand_index, strand) in strands.iter().enumerate() {
        for (residue_id, coordinate) in strand.iter().copied().enumerate() {
            nucleotides.push(Nucleotide {
                chain_id: if strand_index == 0 {
                    "A".into()
                } else {
                    "B".into()
                },
                strand_index,
                residue_id: residue_id as i64,
                insertion_code: None,
                component_id: "DA".into(),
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

fn paper_settings(slices: usize, tube_radius: f64, cell_size: f64) -> HelicalSettings {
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

/// 21 bp B-DNA-like double helix: exactly two nominal turns between the
/// first and final samples.  The expected moment-twist total is therefore
/// near two turns, subject only to end-cap and raster discretization.
fn ideal_helix() -> Duplex {
    let mut strands = [Vec::new(), Vec::new()];
    for i in 0..22 {
        let phase = i as f64 / 10.5 * TAU;
        for (strand_index, strand) in strands.iter_mut().enumerate() {
            let a = phase + strand_index as f64 * std::f64::consts::PI;
            strand.push([7.0 * a.cos(), 7.0 * a.sin(), i as f64 * 3.4]);
        }
    }
    duplex("IDEAL_HELIX", strands)
}

/// Two vertical tubes whose center separation smoothly contracts below
/// `2*r0` and re-expands. The actual union must therefore exhibit
/// `K=2 -> K=1 -> K=2`, which is an analytic merge/split ground truth.
fn merge_split_duplex() -> Duplex {
    let mut strands = [Vec::new(), Vec::new()];
    for i in 0..25 {
        let z = i as f64 - 12.0;
        // At z=0 the centers are 0.6 Å apart (merged for r0=0.75); at
        // both ends they are 5 Å apart (two disconnected disks).
        let half_separation = 0.3 + 2.2 * (z / 12.0).powi(2);
        strands[0].push([-half_separation, 0.0, z]);
        strands[1].push([half_separation, 0.0, z]);
    }
    duplex("MERGE_SPLIT", strands)
}

/// B-DNA-like local winding transported on a superhelical centreline.
/// Low superhelical pitch makes projected transverse planes meet multiple
/// turns: this is a controlled plectoneme-like multi-pass geometry, not a
/// claim that a simple parametric curve is a biological plectoneme.
fn superhelical_duplex(turns: f64, radius: f64, pitch_per_turn: f64, points: usize) -> Duplex {
    let mut strands = [Vec::new(), Vec::new()];
    let pitch_rate = pitch_per_turn / TAU;
    let arc_rate = (radius * radius + pitch_rate * pitch_rate).sqrt();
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
        // tangent × radial: in-plane normal completing a local material frame.
        let normal = [
            tangent[1] * radial[2] - tangent[2] * radial[1],
            tangent[2] * radial[0] - tangent[0] * radial[2],
            tangent[0] * radial[1] - tangent[1] * radial[0],
        ];
        let local_phase = fraction * (points - 1) as f64 / 10.5 * TAU;
        for (strand_index, strand) in strands.iter_mut().enumerate() {
            let phase = local_phase + strand_index as f64 * std::f64::consts::PI;
            let x = 4.0 * phase.cos();
            let y = 4.0 * phase.sin();
            strand.push([
                center[0] + x * radial[0] + y * normal[0],
                center[1] + x * radial[1] + y * normal[1],
                center[2] + x * radial[2] + y * normal[2],
            ]);
        }
    }
    duplex("SUPERHELICAL", strands)
}

fn rotate_y(point: V3, angle: f64) -> V3 {
    [
        angle.cos() * point[0] + angle.sin() * point[2],
        point[1],
        -angle.sin() * point[0] + angle.cos() * point[2],
    ]
}

fn rotated(duplex: &Duplex, angle: f64) -> Duplex {
    let mut out = duplex.clone();
    out.entry_id = format!("{}_ROTATED", duplex.entry_id);
    for nucleotide in &mut out.nucleotides {
        nucleotide.coordinate = rotate_y(nucleotide.coordinate, angle);
    }
    out
}

fn analyze(duplex: &Duplex, settings: HelicalSettings) -> HelicalProfile {
    analyze_helical(duplex, &settings).unwrap()
}

fn duplex_from_shape(entry_id: &str, shape: [Vec<V3>; 2]) -> Duplex {
    duplex(entry_id, shape)
}

#[test]
fn ideal_helix_recovers_its_calibrated_twist_and_two_threads() {
    let profile = analyze(&ideal_helix(), paper_settings(96, 0.5, 0.20));
    assert!(
        (profile.twist_turns.abs() - 2.0).abs() < 0.40,
        "expected approximately two material turns, got {}",
        profile.twist_turns
    );
    let interior = &profile.slices[profile.slices.len() / 4..profile.slices.len() * 3 / 4];
    assert!(
        interior.iter().all(|section| section.components.len() == 2),
        "ordinary interior helix must retain two tube components"
    );
}

#[test]
fn controlled_merge_split_becomes_explicit_k_and_lineage_events() {
    let profile = analyze(&merge_split_duplex(), paper_settings(80, 0.75, 0.15));
    let counts: Vec<usize> = profile
        .slices
        .iter()
        .map(|slice| slice.components.len())
        .collect();
    assert!(
        counts.contains(&1),
        "expected a merged middle section: {counts:?}"
    );
    assert!(
        counts.contains(&2),
        "expected separated end sections: {counts:?}"
    );
    assert!(
        profile
            .lineage
            .events
            .iter()
            .any(|event| event.kind == ComponentEventKind::Merge),
        "merge must be retained in the lineage graph"
    );
    assert!(
        profile
            .lineage
            .events
            .iter()
            .any(|event| event.kind == ComponentEventKind::Split),
        "split must be retained in the lineage graph"
    );
}

#[test]
fn plectoneme_like_superhelix_exposes_multipass_actual_sections() {
    let profile = analyze(
        &superhelical_duplex(2.5, 9.0, 3.0, 65),
        paper_settings(48, 0.50, 0.35),
    );
    let maximum_k = profile
        .slices
        .iter()
        .map(|slice| slice.components.len())
        .max()
        .unwrap_or(0);
    assert!(
        maximum_k >= 3,
        "multi-pass superhelix should not collapse to a two-thread Gaussian surrogate; max K={maximum_k}"
    );
    assert!(profile.lineage.nodes.len() >= profile.slices.len());
}

#[test]
fn wrapped_geometry_is_stable_under_rigid_rotation() {
    let wrapped = superhelical_duplex(1.4, 18.0, 18.0, 49);
    let settings = paper_settings(44, 0.50, 0.35);
    let original = analyze(&wrapped, settings.clone());
    let transformed = analyze(&rotated(&wrapped, 0.73), settings);
    assert_eq!(original.slices.len(), transformed.slices.len());
    assert!(
        (original.twist_turns.abs() - transformed.twist_turns.abs()).abs() < 0.35,
        "rigid rotation changed material twist: {} vs {}",
        original.twist_turns,
        transformed.twist_turns
    );
    let original_max_k = original
        .slices
        .iter()
        .map(|slice| slice.components.len())
        .max()
        .unwrap_or(0);
    let rotated_max_k = transformed
        .slices
        .iter()
        .map(|slice| slice.components.len())
        .max()
        .unwrap_or(0);
    assert_eq!(original_max_k, rotated_max_k);
}

#[test]
fn paper_wrap_separates_local_twist_from_superhelix_handedness() {
    let shape = superhelix_with_local_handedness(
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
    let axis = centerline(&shape).unwrap();
    let superhelix_writhe = edge_vector_writhe(&axis).unwrap();
    let local_writhe = edge_vector_writhe(&shape[0]).unwrap();
    assert!(superhelix_writhe < -0.1, "superhelix={superhelix_writhe}");
    assert!(local_writhe > 0.1, "local strand={local_writhe}");
}

#[test]
fn canonical_b_a_z_fixtures_remain_two_thread_sections() {
    for (entry, shape) in [
        ("B_DNA", b_dna(48).unwrap()),
        ("A_DNA", a_dna(48).unwrap()),
        ("Z_DNA", z_dna(48).unwrap()),
    ] {
        let profile = analyze(
            &duplex_from_shape(entry, shape),
            paper_settings(64, 0.50, 0.20),
        );
        let interior = &profile.slices[profile.slices.len() / 4..profile.slices.len() * 3 / 4];
        assert!(
            interior.iter().all(|slice| slice.components.len() == 2),
            "{entry} should remain a two-thread local duplex"
        );
    }
}

#[test]
fn kink_fixture_bends_without_creating_superhelical_multipass() {
    let shape = kinked_duplex(72, 0.9, 0.4, 0.6).unwrap();
    let profile = analyze(
        &duplex_from_shape("KINKED", shape),
        paper_settings(96, 0.50, 0.20),
    );
    let interior = &profile.slices[profile.slices.len() / 4..profile.slices.len() * 3 / 4];
    let multipass = interior
        .iter()
        .filter(|slice| slice.components.len() >= 3)
        .count();
    assert!(
        multipass * 4 <= interior.len(),
        "a localized bend should not look like a wrapped multi-pass tube"
    );
}

#[test]
fn mirrored_superhelix_reverses_signed_writhe_exactly() {
    let shape = superhelix(96, 1.25, 18.0, 16.0, 7.0, 10.5, 1.0).unwrap();
    let original = edge_vector_writhe(&shape[0]).unwrap();
    let mirrored = mirror_x(&shape);
    let reflected = edge_vector_writhe(&mirrored[0]).unwrap();
    assert!((original + reflected).abs() < 1e-10);
}

#[test]
fn analytic_wrap_homotopy_resolves_indicatrix_branch_stably() {
    let wrapped = superhelix(65, 1.5, 18.0, 16.0, 7.0, 10.5, 1.0).unwrap();
    let control = b_dna(65).unwrap();
    let axis = centerline(&wrapped).unwrap();
    let reference = normalize(sub(*axis.last().unwrap(), axis[0])).unwrap();
    let h20 = indicatrix_homotopy(&wrapped[0], &control[0], reference, 20).unwrap();
    let h40 = indicatrix_homotopy(&wrapped[0], &control[0], reference, 40).unwrap();
    let h80 = indicatrix_homotopy(&wrapped[0], &control[0], reference, 80).unwrap();
    assert_eq!(h20.final_branch_k, h40.final_branch_k);
    assert_eq!(h40.final_branch_k, h80.final_branch_k);
    assert!((h20.continuous_delta_turns - h80.continuous_delta_turns).abs() < 1e-8);
    let mirrored = mirror_x(&wrapped);
    let mirrored_control = mirror_x(&control);
    let mirrored_axis = centerline(&mirrored).unwrap();
    let mirrored_reference =
        normalize(sub(*mirrored_axis.last().unwrap(), mirrored_axis[0])).unwrap();
    let reflected =
        indicatrix_homotopy(&mirrored[0], &mirrored_control[0], mirrored_reference, 40).unwrap();
    assert!((h40.continuous_delta_turns + reflected.continuous_delta_turns).abs() < 1e-8);
}

#[test]
fn analytic_homotopy_writhe_grows_with_superhelical_turns() {
    let control = b_dna(81).unwrap();
    let short = superhelix(81, 0.75, 18.0, 16.0, 7.0, 10.5, 1.0).unwrap();
    let full = superhelix(81, 1.50, 18.0, 16.0, 7.0, 10.5, 1.0).unwrap();
    let short_axis = centerline(&short).unwrap();
    let full_axis = centerline(&full).unwrap();
    let short_reference = normalize(sub(*short_axis.last().unwrap(), short_axis[0])).unwrap();
    let full_reference = normalize(sub(*full_axis.last().unwrap(), full_axis[0])).unwrap();
    let short_delta = indicatrix_homotopy(&short[0], &control[0], short_reference, 80)
        .unwrap()
        .continuous_delta_turns;
    let full_delta = indicatrix_homotopy(&full[0], &control[0], full_reference, 80)
        .unwrap()
        .continuous_delta_turns;
    assert!(short_delta.is_finite() && full_delta.is_finite());
    assert!(full_delta.abs() > short_delta.abs());
}

#[test]
fn analytic_homotopy_branch_survives_nonlinear_schedules() {
    let wrapped = superhelix(65, 1.5, 18.0, 16.0, 7.0, 10.5, 1.0).unwrap();
    let control = b_dna(65).unwrap();
    let axis = centerline(&wrapped).unwrap();
    let reference = normalize(sub(*axis.last().unwrap(), axis[0])).unwrap();
    let linear: Vec<f64> = (0..=80).map(|i| i as f64 / 80.0).collect();
    let quadratic: Vec<f64> = linear.iter().map(|fraction| fraction * fraction).collect();
    let smooth: Vec<f64> = linear
        .iter()
        .map(|fraction| fraction * fraction * (3.0 - 2.0 * fraction))
        .collect();
    let linear_result =
        indicatrix_homotopy_schedule(&wrapped[0], &control[0], reference, &linear).unwrap();
    let quadratic_result =
        indicatrix_homotopy_schedule(&wrapped[0], &control[0], reference, &quadratic).unwrap();
    let smooth_result =
        indicatrix_homotopy_schedule(&wrapped[0], &control[0], reference, &smooth).unwrap();
    assert_eq!(
        linear_result.final_branch_k,
        quadratic_result.final_branch_k
    );
    assert_eq!(linear_result.final_branch_k, smooth_result.final_branch_k);
    assert!(
        (linear_result.continuous_delta_turns - quadratic_result.continuous_delta_turns).abs()
            < 1e-8
    );
    assert!(
        (linear_result.continuous_delta_turns - smooth_result.continuous_delta_turns).abs() < 1e-8
    );
}

#[test]
fn analytic_homotopy_is_stable_under_physical_reference_choice() {
    let wrapped = superhelix(65, 1.5, 18.0, 16.0, 7.0, 10.5, 1.0).unwrap();
    let control = b_dna(65).unwrap();
    let axis = centerline(&wrapped).unwrap();
    let endpoint_reference = normalize(sub(*axis.last().unwrap(), axis[0])).unwrap();
    let axis_reference = [0.0, 0.0, -1.0];
    let transverse_reference = [1.0, 0.0, 0.0];
    let endpoint = indicatrix_homotopy(&wrapped[0], &control[0], endpoint_reference, 80).unwrap();
    let axis_result = indicatrix_homotopy(&wrapped[0], &control[0], axis_reference, 80).unwrap();
    let transverse =
        indicatrix_homotopy(&wrapped[0], &control[0], transverse_reference, 80).unwrap();
    assert!((endpoint.continuous_delta_turns - axis_result.continuous_delta_turns).abs() < 1e-8);
    assert!((endpoint.continuous_delta_turns - transverse.continuous_delta_turns).abs() < 1e-8);
    // The integer branch is a reference-dependent gauge.  The continuous
    // differential is the invariant quantity; a different fixed reference
    // may represent it with a shifted branch label, so branch equality is
    // deliberately not asserted here.
    assert!(endpoint.final_branch_k.abs() <= 8);
    assert!(axis_result.final_branch_k.abs() <= 8);
    assert!(transverse.final_branch_k.abs() <= 8);
}
