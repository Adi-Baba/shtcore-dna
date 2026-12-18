//! Raw-moment twist utilities for the paper tube-section model.

/// Unwrap angles to remove ±π jumps.
pub fn unwrap(angles: &[f64]) -> Vec<f64> {
    let mut out = Vec::with_capacity(angles.len());
    let mut offset = 0.0;
    for (i, angle) in angles.iter().enumerate() {
        if i > 0 {
            let mut delta = angle - angles[i - 1];
            while delta > std::f64::consts::PI {
                delta -= 2.0 * std::f64::consts::PI;
                offset -= 2.0 * std::f64::consts::PI;
            }
            while delta < -std::f64::consts::PI {
                delta += 2.0 * std::f64::consts::PI;
                offset += 2.0 * std::f64::consts::PI;
            }
        }
        out.push(angle + offset);
    }
    out
}

/// Non-uniform finite-difference derivative.
pub fn derivative(heights: &[f64], values: &[f64]) -> Result<Vec<f64>, String> {
    if heights.len() != values.len() || heights.len() < 2 {
        return Err("need at least two samples for a derivative".into());
    }
    let n = heights.len();
    let mut out = vec![0.0; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let (a, b) = if i == 0 {
            (0, 1)
        } else if i == n - 1 {
            (n - 2, n - 1)
        } else {
            (i - 1, i + 1)
        };
        let dh = heights[b] - heights[a];
        if !dh.is_finite() || dh.abs() < 1e-12 {
            return Err("non-positive height spacing in derivative".into());
        }
        *slot = (values[b] - values[a]) / dh;
    }
    Ok(out)
}

/// Trapezoidal integral over non-uniform heights.
pub fn trapz(heights: &[f64], values: &[f64]) -> Result<f64, String> {
    if heights.len() != values.len() || heights.len() < 2 {
        return Err("need at least two samples for integration".into());
    }
    let mut total = 0.0;
    for (h_pair, v_pair) in heights.windows(2).zip(values.windows(2)) {
        let dh = h_pair[1] - h_pair[0];
        if !dh.is_finite() {
            return Err("non-finite height spacing in integral".into());
        }
        total += 0.5 * (v_pair[0] + v_pair[1]) * dh;
    }
    Ok(total)
}

/// Twist density (turns/Å) from anisotropy angles `ψ`; `θ = ψ/2`.
///
/// Unwrap FIRST, then halve: halving the wrapped signal destroys the
/// winding (wrapped `ψ` has period 2π per θ-turn; halved-wrapped
/// oscillates with net zero). Matches the documented `θ(h) = ψ(h)/2`
/// with continuous `ψ`.
pub fn moment_twist_density(heights: &[f64], psi: &[f64]) -> Result<Vec<f64>, String> {
    let unwrapped = unwrap(psi);
    let half: Vec<f64> = unwrapped.iter().map(|p| p / 2.0).collect();
    let dtheta = derivative(heights, &half)?;
    Ok(dtheta
        .iter()
        .map(|d| d / (2.0 * std::f64::consts::PI))
        .collect())
}

/// Anisotropy angle `ψ = atan2(2Qxy, Qxx−Qyy)` from summed moments.
pub fn anisotropy_angle(qxx: f64, qyy: f64, qxy: f64) -> f64 {
    (2.0 * qxy).atan2(qxx - qyy)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unwrap_removes_branch_cut() {
        let angles = vec![3.0, -3.0];
        let u = unwrap(&angles);
        assert!(
            (u[1] - u[0] - (2.0 * std::f64::consts::PI - 6.0 + 6.0)).abs() < 1e-9
                || (u[1] - (-3.0 + 2.0 * std::f64::consts::PI)).abs() < 1e-12
        );
    }

    #[test]
    fn trapz_linear_exact() {
        let h = vec![0.0, 1.0, 2.0];
        let v = vec![0.0, 1.0, 2.0];
        assert!((trapz(&h, &v).unwrap() - 2.0).abs() < 1e-12);
    }
}
