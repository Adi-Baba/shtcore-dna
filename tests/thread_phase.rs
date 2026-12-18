//! Acceptance of the thread-phase coherence observable on analytic fixtures.
//!
//! The helical-class gate is fixed here, between the alpha-helix fixture
//! and the beta-strand null, before any real backbone is classified:
//! |slope| >= 0.05 turns/Å and R² >= 0.90, promoted only on cross-density
//! convergence. Crossing-region threads of tightly wound coils are not
//! local-helix reporters (their components are multi-turn crossing blobs),
//! so coil coverage stays in `protein_geometry.rs` (K/rotation/mirror) and
//! is not asserted here.
use shtdna::sht::backbone::{BackboneSettings, section_backbone};
use shtdna::sht::geometry::{
    AlphaHelixParams, BetaStrandParams, alpha_helix, beta_strand, mirror_trace,
};
use shtdna::sht::thread::{
    AuditedOrbit, AuditedThread, audit_orbits, audit_threads, orbit_threads, thread_phases,
};

const HELICAL_MIN_SLOPE_TEST: f64 = 0.05;

fn settings_for(slices: usize) -> BackboneSettings {
    BackboneSettings {
        slices,
        tube_radius: 1.0,
        cell_size: 0.35,
        ..Default::default()
    }
}

fn audited(traces: &[Vec<shtdna::geom::vec3::V3>], coarse_slices: usize) -> Vec<AuditedThread> {
    let coarse_worked = section_backbone(traces, &settings_for(coarse_slices)).unwrap();
    let coarse = thread_phases(&coarse_worked.sections, &coarse_worked.graph).unwrap();
    let fine_worked = section_backbone(traces, &settings_for(coarse_slices * 2)).unwrap();
    let fine = thread_phases(&fine_worked.sections, &fine_worked.graph).unwrap();
    audit_threads(&coarse, &fine)
}

fn audited_orbits(
    traces: &[Vec<shtdna::geom::vec3::V3>],
    coarse_slices: usize,
) -> Vec<AuditedOrbit> {
    let coarse_worked = section_backbone(traces, &settings_for(coarse_slices)).unwrap();
    let coarse = orbit_threads(&coarse_worked.graph).unwrap();
    let fine_worked = section_backbone(traces, &settings_for(coarse_slices * 2)).unwrap();
    let fine = orbit_threads(&fine_worked.graph).unwrap();
    audit_orbits(&coarse, &fine)
}

#[test]
fn helix_thread_recovers_local_turn_rate_convergently() {
    // Converged density (96/192 slices): the turn rate must be recovered,
    // not merely separated from zero.
    let helix = alpha_helix(AlphaHelixParams::default()).unwrap();
    let threads = audited(&[helix], 96);
    assert_eq!(threads.len(), 1, "single tube must track as one thread");
    let thread = &threads[0];
    assert!(
        thread.converged,
        "helix thread must converge across densities"
    );
    assert!(
        (thread.thread.slope_turns_per_angstrom - 1.0 / 5.4).abs() < 0.1 / 5.4,
        "helix thread slope must match the analytic turn rate, got {}",
        thread.thread.slope_turns_per_angstrom
    );
    assert!(thread.thread.linearity_r2 > 0.98);
    assert!(thread.thread.helical_class);
}

#[test]
fn helix_mirror_reverses_thread_slope_convergently() {
    let helix = alpha_helix(AlphaHelixParams::default()).unwrap();
    let forward = audited(std::slice::from_ref(&helix), 96);
    let mirrored = audited(&[mirror_trace(&helix)], 96);
    assert_eq!(forward.len(), 1);
    assert_eq!(mirrored.len(), 1);
    assert!(forward[0].converged && mirrored[0].converged);
    let (a, b) = (
        forward[0].thread.slope_turns_per_angstrom,
        mirrored[0].thread.slope_turns_per_angstrom,
    );
    assert!(
        (a + b).abs() < 0.02,
        "mirror must reverse thread slope: {a} vs {b}"
    );
    assert!(mirrored[0].thread.helical_class);
}

#[test]
fn beta_strand_thread_stays_flat_and_converged() {
    let strand = beta_strand(BetaStrandParams::default()).unwrap();
    let threads = audited(&[strand], 48);
    assert_eq!(threads.len(), 1);
    let thread = &threads[0];
    assert!(
        thread.converged,
        "null thread must converge, not merely vanish"
    );
    assert!(
        thread.thread.slope_turns_per_angstrom.abs() < 0.02,
        "extended strand must not wind phase, got {}",
        thread.thread.slope_turns_per_angstrom
    );
    assert!(!thread.thread.helical_class);
}

#[test]
fn beta_strand_pair_tracks_two_flat_threads() {
    let first = beta_strand(BetaStrandParams::default()).unwrap();
    let second = beta_strand(BetaStrandParams {
        offset: 4.8,
        ..BetaStrandParams::default()
    })
    .unwrap();
    let threads = audited(&[first, second], 96);
    assert_eq!(threads.len(), 2, "separated strands must track separately");
    assert!(
        threads.iter().all(|t| t.converged),
        "null threads must converge"
    );
    assert!(
        threads.iter().all(|t| !t.thread.helical_class),
        "no extended-strand thread may classify helical"
    );
}

#[test]
fn orbit_thread_recovers_material_turn_rate_tilt_free() {
    // The centroid orbit rotates at the material rate (1x), not the
    // anisotropy rate (2x): expected slope is 1/5.4 turns/Å.
    let helix = alpha_helix(AlphaHelixParams::default()).unwrap();
    let orbits = audited_orbits(&[helix], 48);
    assert_eq!(orbits.len(), 1, "single tube must track as one orbit");
    let orbit = &orbits[0];
    assert!(
        orbit.converged,
        "orbit thread must converge across densities"
    );
    assert!(
        orbit.thread.fit_ok,
        "helix centroids must admit a circle fit"
    );
    // The orbit radius is curvature-contracted below the backbone radius
    // (fat tube on a tight helix pulls section centroids inward); the
    // contract is the gate band, not exact radius recovery.
    assert!(
        (1.0..=2.5).contains(&orbit.thread.orbit_radius),
        "orbit radius must clear the gate inside the backbone envelope, got {}",
        orbit.thread.orbit_radius
    );
    assert!(
        (orbit.thread.slope_turns_per_angstrom - 1.0 / 5.4).abs() < 0.1 / 5.4,
        "orbit slope must match the material turn rate, got {}",
        orbit.thread.slope_turns_per_angstrom
    );
    assert!(orbit.thread.linearity_r2 > 0.95);
    assert!(orbit.thread.helical_class);
}

#[test]
fn orbit_mirror_reverses_slope() {
    let helix = alpha_helix(AlphaHelixParams::default()).unwrap();
    let forward = audited_orbits(std::slice::from_ref(&helix), 48);
    let mirrored = audited_orbits(&[mirror_trace(&helix)], 48);
    assert_eq!(forward.len(), 1);
    assert_eq!(mirrored.len(), 1);
    assert!(forward[0].converged && mirrored[0].converged);
    let (a, b) = (
        forward[0].thread.slope_turns_per_angstrom,
        mirrored[0].thread.slope_turns_per_angstrom,
    );
    assert!(
        (a + b).abs() < 0.02,
        "mirror must reverse orbit slope: {a} vs {b}"
    );
    assert!(mirrored[0].thread.helical_class);
}

#[test]
fn orbit_strand_fails_closed_as_non_helical() {
    // Collinear extended-strand centroids admit no circle: the orbit is
    // reported unfit with zero radius, never silently helical.
    let strand = beta_strand(BetaStrandParams::default()).unwrap();
    let orbits = audited_orbits(&[strand], 48);
    assert_eq!(orbits.len(), 1);
    let orbit = &orbits[0];
    assert!(
        !orbit.thread.fit_ok,
        "strand centroids must not admit a circle"
    );
    assert_eq!(orbit.thread.orbit_radius, 0.0);
    assert!(!orbit.thread.helical_class);
}

#[test]
fn orbit_coarse_alias_is_rejected_not_promoted() {
    // At 16 slices the 1x material ramp (0.185 turns/Å over 3.375 Å steps)
    // aliases past Nyquist; the audit must refuse it.
    let helix = alpha_helix(AlphaHelixParams::default()).unwrap();
    let orbits = audited_orbits(&[helix], 16);
    assert_eq!(orbits.len(), 1);
    assert!(
        !orbits[0].converged,
        "aliased orbit slopes must not converge"
    );
    assert!(!orbits[0].thread.helical_class);
}

fn circular_track(
    slices: usize,
    total_turns: f64,
    radius: f64,
) -> shtdna::sht::lineage::LineageGraph {
    use shtdna::sht::lineage::{ComponentEdge, ComponentNode, LineageGraph};
    let mut nodes = Vec::with_capacity(slices);
    for i in 0..slices {
        let phase = i as f64 / slices as f64 * total_turns * 2.0 * std::f64::consts::PI;
        let centroid = [radius * phase.cos(), radius * phase.sin()];
        nodes.push(ComponentNode {
            id: i,
            slice_index: i,
            component_index: 0,
            height: i as f64,
            centroid,
            area: std::f64::consts::PI,
        });
    }
    let edges = (0..slices - 1)
        .map(|i| ComponentEdge {
            from: i,
            to: i + 1,
            centroid_distance: 0.5,
            log_area_change: 0.0,
            score: 1.0,
        })
        .collect();
    LineageGraph {
        nodes,
        edges,
        events: Vec::new(),
    }
}

#[test]
fn sub_turn_arc_is_refused_despite_coherent_slope() {
    // Half a turn at coherent slope: geometrically indistinguishable from a
    // steadily curving loop, so promotion is refused even though slope, R²,
    // and radius all clear their gates.
    let graph = circular_track(8, 0.5, 2.0);
    let orbits = orbit_threads(&graph).unwrap();
    assert_eq!(orbits.len(), 1);
    let orbit = &orbits[0];
    assert!(orbit.fit_ok);
    assert!(
        orbit.slope_turns_per_angstrom.abs() >= HELICAL_MIN_SLOPE_TEST,
        "arc must wind coherently, got {}",
        orbit.slope_turns_per_angstrom
    );
    assert!(orbit.linearity_r2 > 0.99);
    assert!(orbit.orbit_radius >= 1.0);
    assert!(!orbit.helical_class, "sub-turn arc must not promote");
}

#[test]
fn multi_turn_arc_promotes() {
    // Same construction spanning two full turns: the span gate passes and
    // the coherent orbit promotes.
    let graph = circular_track(24, 2.0, 2.0);
    let orbits = orbit_threads(&graph).unwrap();
    assert_eq!(orbits.len(), 1);
    assert!(orbits[0].helical_class);
}

#[test]
fn coarse_sampling_alias_is_rejected_not_promoted() {
    // 32 slices over the 10-turn helix aliases the fast phase ramp to the
    // wrong sign at R² ≈ 1 with the raw gate still firing. The audit must
    // refuse promotion rather than report a confident wrong answer.
    let helix = alpha_helix(AlphaHelixParams::default()).unwrap();
    let threads = audited(&[helix], 32);
    assert_eq!(threads.len(), 1);
    assert!(
        !threads[0].converged,
        "aliased coarse/fine slopes must not converge"
    );
    assert!(
        !threads[0].thread.helical_class,
        "unconverged thread must not promote even with a passing raw slope"
    );
}
