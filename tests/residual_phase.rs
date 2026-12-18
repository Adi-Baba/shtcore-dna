//! Fixture acceptance for hierarchy-aware residual twist.
//!
//! The helical gate (|slope| >= 0.15 turns/residue, R² >= 0.85) is fixed
//! here between the alpha-helix/coil fixtures and the beta-strand null,
//! before any real backbone is classified. Windowed classification is
//! accepted on the same fixtures so mixed chains report fractions.
use shtdna::sht::geometry::{
    AlphaHelixParams, BetaStrandParams, CoiledCoilParams, RESIDUAL_SMOOTHING_WINDOW,
    RESIDUAL_WINDOW_LEN, alpha_helix, beta_strand, coiled_coil, mirror_trace, residual_twist_phase,
    residual_windows,
};

const SHORT_WINDOW_LEN: usize = 9;
const SHORT_SMOOTHING: usize = 5;

#[test]
fn residual_recovers_helix_turn_rate() {
    let helix = alpha_helix(AlphaHelixParams::default()).unwrap();
    let twist = residual_twist_phase(&helix, RESIDUAL_SMOOTHING_WINDOW).unwrap();
    assert!(
        (twist.slope_turns_per_residue - 1.0 / 3.6).abs() < 0.1 / 3.6,
        "got {}",
        twist.slope_turns_per_residue
    );
    assert!(twist.linearity_r2 > 0.90);
    assert!(twist.helical_class);
}

#[test]
fn residual_mirror_reverses_slope() {
    let helix = alpha_helix(AlphaHelixParams::default()).unwrap();
    let forward = residual_twist_phase(&helix, RESIDUAL_SMOOTHING_WINDOW).unwrap();
    let backward = residual_twist_phase(&mirror_trace(&helix), RESIDUAL_SMOOTHING_WINDOW).unwrap();
    assert!(
        (forward.slope_turns_per_residue + backward.slope_turns_per_residue).abs() < 0.03,
        "mirror must reverse residual slope"
    );
    assert!(backward.helical_class);
}

#[test]
fn residual_rejects_beta_strand() {
    let strand = beta_strand(BetaStrandParams::default()).unwrap();
    let flat = residual_twist_phase(&strand, RESIDUAL_SMOOTHING_WINDOW).unwrap();
    assert!(flat.linearity_r2 < 0.5, "r2={}", flat.linearity_r2);
    assert!(!flat.helical_class);
}

#[test]
fn residual_sees_through_superhelix_hierarchy() {
    // Both coil chains wind locally at 1/3.6 turns per residue around a
    // left-handed superhelix; smoothing absorbs the superhelix and the
    // residual recovers the local rate on each chain.
    let coil = coiled_coil(CoiledCoilParams::default()).unwrap();
    for chain in &coil {
        let twist = residual_twist_phase(chain, RESIDUAL_SMOOTHING_WINDOW).unwrap();
        assert!(
            (twist.slope_turns_per_residue - 1.0 / 3.6).abs() < 0.15 / 3.6,
            "got {}",
            twist.slope_turns_per_residue
        );
        assert!(twist.helical_class);
    }
}

#[test]
fn short_windows_cover_short_helices_and_reject_strand() {
    // Nine-residue windows with five-residue smoothing: every window of a
    // short helix must classify helical, no window of the null may.
    let helix = alpha_helix(AlphaHelixParams {
        residues: 12,
        ..AlphaHelixParams::default()
    })
    .unwrap();
    let windows = residual_windows(&helix, SHORT_WINDOW_LEN, SHORT_SMOOTHING).unwrap();
    assert_eq!(windows.len(), 4);
    assert!(
        windows.iter().all(|w| w.twist.helical_class),
        "short helix windows must all classify helical"
    );
    let strand = beta_strand(BetaStrandParams::default()).unwrap();
    let flat = residual_windows(&strand, SHORT_WINDOW_LEN, SHORT_SMOOTHING).unwrap();
    assert!(
        flat.iter().all(|w| !w.twist.helical_class),
        "no short strand window may classify helical"
    );
    let coil = coiled_coil(CoiledCoilParams::default()).unwrap();
    for chain in &coil {
        let local: Vec<_> = residual_windows(chain, SHORT_WINDOW_LEN, SHORT_SMOOTHING).unwrap();
        assert!(
            local.iter().all(|w| w.twist.helical_class),
            "short coil windows must see through the superhelix"
        );
    }
}

#[test]
fn residual_windows_cover_helix_and_reject_strand() {
    let helix = alpha_helix(AlphaHelixParams::default()).unwrap();
    let windows = residual_windows(&helix, RESIDUAL_WINDOW_LEN, RESIDUAL_SMOOTHING_WINDOW).unwrap();
    assert_eq!(windows.len(), 37 - RESIDUAL_WINDOW_LEN + 1);
    assert!(
        windows.iter().all(|w| w.twist.helical_class),
        "every helix window must classify helical"
    );
    let strand = beta_strand(BetaStrandParams::default()).unwrap();
    let flat = residual_windows(&strand, RESIDUAL_WINDOW_LEN, RESIDUAL_SMOOTHING_WINDOW).unwrap();
    assert!(
        flat.iter().all(|w| !w.twist.helical_class),
        "no strand window may classify helical"
    );
    assert!(residual_windows(&helix[..8], RESIDUAL_WINDOW_LEN, RESIDUAL_SMOOTHING_WINDOW).is_err());
    assert!(residual_windows(&helix, 8, RESIDUAL_SMOOTHING_WINDOW).is_err());
}
