/// Relaxed twist and global supercoiling density used by the paper profile.
pub const DEFAULT_BP_PER_TURN: f64 = 10.5;

/// Relaxed total twist for `base_pairs` at `bp_per_turn`.
pub fn relaxed_twist(base_pairs: usize, bp_per_turn: f64) -> Result<f64, String> {
    if !bp_per_turn.is_finite() || bp_per_turn <= 0.0 {
        return Err("base pairs per turn must be positive".into());
    }
    Ok(base_pairs as f64 / bp_per_turn)
}

/// Global supercoiling density using the paper profile's axis-winding term:
/// `σ = (Tw + W_axis − Tw0) / Tw0`.
pub fn global_sigma(twist: f64, axis_winding: f64, relaxed: f64) -> Result<f64, String> {
    if !twist.is_finite() || !axis_winding.is_finite() || !relaxed.is_finite() {
        return Err("non-finite twist/axis-winding/relaxed input".into());
    }
    if relaxed.abs() < 1e-12 {
        return Err("relaxed twist is zero".into());
    }
    Ok((twist + axis_winding - relaxed) / relaxed)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn relaxed_twist_convention() {
        assert!((relaxed_twist(21, 10.5).unwrap() - 2.0).abs() < 1e-12);
        assert!(relaxed_twist(21, 0.0).is_err());
    }

    #[test]
    fn sigma_zero_when_relaxed() {
        assert!(global_sigma(2.0, 0.0, 2.0).unwrap().abs() < 1e-12);
        assert!(global_sigma(2.0, 0.0, 0.0).is_err());
    }
}
