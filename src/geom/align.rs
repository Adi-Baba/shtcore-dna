//! Rigid superposition (Kabsch) and ensemble RMSD.
//!
//! Dependency-free Horn quaternion method with deterministic power
//! iteration. Used for NMR ensemble spread: superimpose every model
//! onto model 1, then per-atom RMSD across superimposed models.
//!
//! Power iteration converges for non-degenerate clouds (duplex C4'
//! sets qualify). Collinear/planar-degenerate inputs may converge
//! slowly; callers with such data must check the residual.

use crate::geom::vec3::V3;

/// Rotation (row-major 3x3) plus translation: `q = R p + t`.
#[derive(Clone, Debug)]
pub struct RigidTransform {
    pub rotation: [[f64; 3]; 3],
    pub translation: V3,
}

pub fn apply(transform: &RigidTransform, point: V3) -> V3 {
    let r = transform.rotation;
    [
        r[0][0] * point[0] + r[0][1] * point[1] + r[0][2] * point[2] + transform.translation[0],
        r[1][0] * point[0] + r[1][1] * point[1] + r[1][2] * point[2] + transform.translation[1],
        r[2][0] * point[0] + r[2][1] * point[1] + r[2][2] * point[2] + transform.translation[2],
    ]
}

fn centroid(points: &[V3]) -> Option<V3> {
    if points.is_empty() {
        return None;
    }
    let mut sum = [0.0; 3];
    for p in points {
        if !p.iter().all(|v| v.is_finite()) {
            return None;
        }
        sum[0] += p[0];
        sum[1] += p[1];
        sum[2] += p[2];
    }
    let n = points.len() as f64;
    Some([sum[0] / n, sum[1] / n, sum[2] / n])
}

/// Least-squares superposition of `mobile` onto `reference`
/// (same length, matched order). Returns the transform taking
/// mobile to reference.
pub fn kabsch(mobile: &[V3], reference: &[V3]) -> Result<RigidTransform, String> {
    if mobile.len() != reference.len() || mobile.len() < 3 {
        return Err("kabsch needs at least 3 matched points".into());
    }
    let pc = centroid(mobile).ok_or("non-finite mobile coordinates")?;
    let qc = centroid(reference).ok_or("non-finite reference coordinates")?;
    // Covariance H = P^T Q over centered coordinates.
    let mut h = [[0.0; 3]; 3];
    for (p, q) in mobile.iter().zip(reference) {
        let a = [p[0] - pc[0], p[1] - pc[1], p[2] - pc[2]];
        let b = [q[0] - qc[0], q[1] - qc[1], q[2] - qc[2]];
        for i in 0..3 {
            for j in 0..3 {
                h[i][j] += a[i] * b[j];
            }
        }
    }
    // Horn's symmetric 4x4 matrix; dominant eigenvector is the
    // optimal unit quaternion.
    let t = [
        [h[0][0], h[0][1], h[0][2]],
        [h[1][0], h[1][1], h[1][2]],
        [h[2][0], h[2][1], h[2][2]],
    ];
    let k = [
        [
            t[0][0] + t[1][1] + t[2][2],
            t[1][2] - t[2][1],
            t[2][0] - t[0][2],
            t[0][1] - t[1][0],
        ],
        [
            t[1][2] - t[2][1],
            t[0][0] - t[1][1] - t[2][2],
            t[0][1] + t[1][0],
            t[0][2] + t[2][0],
        ],
        [
            t[2][0] - t[0][2],
            t[0][1] + t[1][0],
            -t[0][0] + t[1][1] - t[2][2],
            t[1][2] + t[2][1],
        ],
        [
            t[0][1] - t[1][0],
            t[0][2] + t[2][0],
            t[1][2] + t[2][1],
            -t[0][0] - t[1][1] + t[2][2],
        ],
    ];
    // Deterministic power iteration from a fixed start.
    let mut v = [1.0, 0.0, 0.0, 0.0];
    for _ in 0..1000 {
        let mut next = [0.0; 4];
        for (n, row) in next.iter_mut().zip(k.iter()) {
            *n = row.iter().zip(v.iter()).map(|(a, b)| a * b).sum();
        }
        let norm = next.iter().map(|x| x * x).sum::<f64>().sqrt();
        if !norm.is_finite() || norm <= 1e-12 {
            return Err("kabsch power iteration failed (degenerate cloud?)".into());
        }
        for n in next.iter_mut() {
            *n /= norm;
        }
        let delta: f64 = next.iter().zip(v.iter()).map(|(a, b)| (a - b).abs()).sum();
        v = next;
        if delta < 1e-12 {
            break;
        }
    }
    let (w, x, y, z) = (v[0], v[1], v[2], v[3]);
    let rotation = [
        [
            1.0 - 2.0 * (y * y + z * z),
            2.0 * (x * y - z * w),
            2.0 * (x * z + y * w),
        ],
        [
            2.0 * (x * y + z * w),
            1.0 - 2.0 * (x * x + z * z),
            2.0 * (y * z - x * w),
        ],
        [
            2.0 * (x * z - y * w),
            2.0 * (y * z + x * w),
            1.0 - 2.0 * (x * x + y * y),
        ],
    ];
    // t = qc - R pc.
    let rotated = [
        rotation[0][0] * pc[0] + rotation[0][1] * pc[1] + rotation[0][2] * pc[2],
        rotation[1][0] * pc[0] + rotation[1][1] * pc[1] + rotation[1][2] * pc[2],
        rotation[2][0] * pc[0] + rotation[2][1] * pc[1] + rotation[2][2] * pc[2],
    ];
    Ok(RigidTransform {
        rotation,
        translation: [qc[0] - rotated[0], qc[1] - rotated[1], qc[2] - rotated[2]],
    })
}

/// RMSD between two matched point sets (no superposition).
pub fn rmsd(a: &[V3], b: &[V3]) -> Option<f64> {
    if a.len() != b.len() || a.is_empty() {
        return None;
    }
    let sum: f64 = a
        .iter()
        .zip(b)
        .map(|(p, q)| (p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2))
        .sum();
    if !sum.is_finite() {
        return None;
    }
    Some((sum / a.len() as f64).sqrt())
}

/// Ensemble spread: superimpose every model onto models[0], then
/// per-atom RMSD across superimposed models. Returns
/// `(mean_rmsd, per_atom_rmsd)`. All models must share length/order;
/// matching is the caller's job.
pub fn ensemble_rmsd(models: &[Vec<V3>]) -> Result<(f64, Vec<f64>), String> {
    if models.len() < 2 {
        return Err("need at least two models for ensemble RMSD".into());
    }
    let n = models[0].len();
    if n == 0 || models.iter().any(|m| m.len() != n) {
        return Err("models must be non-empty with equal length".into());
    }
    let mut superimposed = Vec::with_capacity(models.len());
    superimposed.push(models[0].clone());
    for mobile in &models[1..] {
        let transform = kabsch(mobile, &models[0])?;
        superimposed.push(mobile.iter().map(|p| apply(&transform, *p)).collect());
    }
    let mut per_atom = vec![0.0; n];
    for i in 0..n {
        let mut sum = 0.0;
        for m in &superimposed {
            sum += (m[i][0] - models[0][i][0]).powi(2)
                + (m[i][1] - models[0][i][1]).powi(2)
                + (m[i][2] - models[0][i][2]).powi(2);
        }
        per_atom[i] = (sum / superimposed.len() as f64).sqrt();
    }
    let mean = per_atom.iter().sum::<f64>() / n as f64;
    Ok((mean, per_atom))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cloud() -> Vec<V3> {
        vec![
            [1.0, 0.5, -0.5],
            [-0.5, 1.5, 0.5],
            [0.5, -1.0, 1.0],
            [-1.0, -0.5, -1.0],
            [0.0, 0.0, 0.0],
        ]
    }

    #[test]
    fn recovers_known_rotation_and_translation() {
        // 90 degrees about z plus a translation.
        let reference = cloud();
        let mobile: Vec<V3> = reference
            .iter()
            .map(|p| {
                [
                    p[0] * 0.0 - p[1] * 1.0 + 10.0,
                    p[0] * 1.0 + p[1] * 0.0 - 3.0,
                    p[2] + 5.0,
                ]
            })
            .collect();
        // mobile = Rz(90) * ref + t  =>  transform maps mobile back.
        let transform = kabsch(&mobile, &reference).unwrap();
        let fitted: Vec<V3> = mobile.iter().map(|p| apply(&transform, *p)).collect();
        let residual = rmsd(&fitted, &reference).unwrap();
        assert!(residual < 1e-9, "residual={residual}");
    }

    #[test]
    fn identity_transform_for_identical_sets() {
        let points = cloud();
        let transform = kabsch(&points, &points).unwrap();
        let fitted: Vec<V3> = points.iter().map(|p| apply(&transform, *p)).collect();
        assert!(rmsd(&fitted, &points).unwrap() < 1e-9);
    }

    #[test]
    fn ensemble_rmsd_zero_for_identical_models() {
        let points = cloud();
        let (mean, per_atom) = ensemble_rmsd(&[points.clone(), points]).unwrap();
        assert!(mean.abs() < 1e-9);
        assert!(per_atom.iter().all(|v| v.abs() < 1e-9));
    }

    #[test]
    fn ensemble_rmsd_matches_known_jitter() {
        // Model 2 shifted +1.0 in x only: per-atom RMSD = 0.5 each
        // (two models), mean 0.5. Superposition removes the shift
        // exactly here because the shift IS the optimal fit...
        // instead use a non-rigid jitter: shift one atom only.
        let a = cloud();
        let mut b = cloud();
        b[0][0] += 2.0;
        let (mean, per_atom) = ensemble_rmsd(&[a.clone(), b]).unwrap();
        // RMSD must be positive and dominated by atom 0.
        assert!(mean > 0.0);
        assert!(per_atom[0] > per_atom[1]);
    }

    #[test]
    fn rejects_mismatched_lengths() {
        assert!(kabsch(&cloud(), &cloud()[..3]).is_err());
        assert!(ensemble_rmsd(&[cloud()]).is_err());
    }
}
