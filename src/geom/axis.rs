/// Principal-axis estimation for the paper tube-section model.
use crate::geom::vec3::{V3, dot, sub};

/// PCA axis of a point cloud via symmetric Jacobi eigensolver.
/// Deterministic sign: largest-magnitude component made positive.
/// Errors on tied largest eigenvalues (direction not unique).
pub fn pca_axis(points: &[V3]) -> Result<V3, String> {
    let n = points.len();
    if n < 2 {
        return Err("need at least two points for a principal axis".into());
    }
    let mut centroid = [0.0; 3];
    for p in points {
        centroid = [centroid[0] + p[0], centroid[1] + p[1], centroid[2] + p[2]];
    }
    centroid = [
        centroid[0] / n as f64,
        centroid[1] / n as f64,
        centroid[2] / n as f64,
    ];
    let mut cov = [[0.0; 3]; 3];
    for p in points {
        let d = sub(*p, centroid);
        for i in 0..3 {
            for j in 0..3 {
                cov[i][j] += d[i] * d[j];
            }
        }
    }
    for row in cov.iter_mut() {
        for v in row.iter_mut() {
            *v /= n as f64;
        }
    }
    let (values, vectors) = jacobi(cov)?;
    let mut best = 0;
    for i in 1..3 {
        if values[i] > values[best] + 1e-12 {
            best = i;
        }
    }
    if (0..3).any(|i| i != best && (values[i] - values[best]).abs() <= 1e-12) {
        return Err("largest eigenvalue is tied; axis not unique".into());
    }
    let mut axis = vectors[best];
    let norm = dot(axis, axis).sqrt();
    if !norm.is_finite() || norm <= 0.0 {
        return Err("degenerate principal axis".into());
    }
    axis = [axis[0] / norm, axis[1] / norm, axis[2] / norm];
    let mut pivot = 0;
    for i in 1..3 {
        if axis[i].abs() > axis[pivot].abs() {
            pivot = i;
        }
    }
    if axis[pivot] < 0.0 {
        axis = [-axis[0], -axis[1], -axis[2]];
    }
    Ok(axis)
}

/// Project points onto `axis` (retains coordinate-origin convention).
pub fn project_heights(points: &[V3], axis: V3) -> Vec<f64> {
    points.iter().map(|p| dot(*p, axis)).collect()
}

fn jacobi(mut a: [[f64; 3]; 3]) -> Result<([f64; 3], [V3; 3]), String> {
    let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for _ in 0..64 {
        let mut p = 0;
        let mut q = 1;
        let mut max = a[0][1].abs();
        for (i, row) in a.iter().enumerate() {
            for (j, value) in row.iter().enumerate().skip(i + 1) {
                if value.abs() > max {
                    max = value.abs();
                    p = i;
                    q = j;
                }
            }
        }
        if max < 1e-14 {
            break;
        }
        let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
        let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
        let c = 1.0 / (t * t + 1.0).sqrt();
        let s = t * c;
        let app = a[p][p];
        let aqq = a[q][q];
        let apq = a[p][q];
        a[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
        a[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
        a[p][q] = 0.0;
        a[q][p] = 0.0;
        let mut updates = Vec::new();
        for (r, row) in a.iter().enumerate() {
            if r != p && r != q {
                let arp = row[p];
                let arq = row[q];
                updates.push((r, c * arp - s * arq, s * arp + c * arq));
            }
        }
        for (r, new_p, new_q) in updates {
            a[r][p] = new_p;
            a[p][r] = new_p;
            a[r][q] = new_q;
            a[q][r] = new_q;
        }
        for row in v.iter_mut() {
            let vrp = row[p];
            let vrq = row[q];
            row[p] = c * vrp - s * vrq;
            row[q] = s * vrp + c * vrq;
        }
    }
    for row in &a {
        for value in row {
            if !value.is_finite() {
                return Err("non-finite covariance in Jacobi solver".into());
            }
        }
    }
    // Columns of the accumulated rotation are the eigenvectors
    // (V is right-multiplied by each Jacobi rotation). Returning rows
    // instead is a silent, catastrophic bug: for axis-aligned clouds
    // both coincide, so only an oblique test catches it.
    let columns = [
        [v[0][0], v[1][0], v[2][0]],
        [v[0][1], v[1][1], v[2][1]],
        [v[0][2], v[1][2], v[2][2]],
    ];
    Ok(([a[0][0], a[1][1], a[2][2]], columns))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pca_finds_helix_axis() {
        let mut points = Vec::new();
        for i in 0..100 {
            let t = i as f64 * 0.3;
            points.push([t.cos(), t.sin(), t * 0.5]);
        }
        let axis = pca_axis(&points).unwrap();
        assert!(axis[2].abs() > 0.9, "axis={axis:?}");
    }

    #[test]
    fn pca_finds_oblique_line_direction() {
        // Rank-1 cloud along an oblique direction: rows-vs-columns
        // confusion in the eigensolver returns a wrong vector here
        // while passing axis-aligned tests.
        let d = [1.0f64, 2.0, 3.0];
        let norm = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        let points: Vec<[f64; 3]> = (-5..=5)
            .map(|i| [d[0] * i as f64, d[1] * i as f64, d[2] * i as f64])
            .collect();
        let axis = pca_axis(&points).unwrap();
        let want = [d[0] / norm, d[1] / norm, d[2] / norm];
        let dot = (axis[0] * want[0] + axis[1] * want[1] + axis[2] * want[2]).abs();
        assert!((dot - 1.0).abs() < 1e-9, "axis={axis:?}");
    }

    #[test]
    fn pca_rejects_tie() {
        // Symmetric cross in the xy-plane: x and y variances tie.
        let points = vec![
            [1.0, 0.0, 0.0],
            [-1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, -1.0, 0.0],
        ];
        assert!(pca_axis(&points).is_err());
    }
}
