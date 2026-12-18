//! Deterministic transverse frame for paper tube sections.
use crate::geom::vec3::V3;

/// Orthonormal transverse frame for `axis`.
///
/// Chooses least-aligned Cartesian seed, avoiding unstable near-parallel
/// cross products while keeping output deterministic.
pub fn transverse_frame(axis: V3) -> Result<(V3, V3), String> {
    let mut seed = [1.0, 0.0, 0.0];
    let mut best = axis[0].abs();
    if axis[1].abs() < best {
        seed = [0.0, 1.0, 0.0];
        best = axis[1].abs();
    }
    if axis[2].abs() < best {
        seed = [0.0, 0.0, 1.0];
    }
    let dot = seed[0] * axis[0] + seed[1] * axis[1] + seed[2] * axis[2];
    let mut u = [
        seed[0] - dot * axis[0],
        seed[1] - dot * axis[1],
        seed[2] - dot * axis[2],
    ];
    let norm = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
    if !norm.is_finite() || norm < 1e-12 {
        return Err("degenerate transverse frame".into());
    }
    u = [u[0] / norm, u[1] / norm, u[2] / norm];
    let v = [
        axis[1] * u[2] - axis[2] * u[1],
        axis[2] * u[0] - axis[0] * u[2],
        axis[0] * u[1] - axis[1] * u[0],
    ];
    Ok((u, v))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn frame_orthonormal() {
        let (u, v) = transverse_frame([0.0, 0.0, 1.0]).unwrap();
        assert!((u[0] - 1.0).abs() < 1e-12 || (u[1] - 1.0).abs() < 1e-12);
        let dot = u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
        assert!(dot.abs() < 1e-12);
    }
}
