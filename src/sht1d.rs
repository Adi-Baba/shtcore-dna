//! 1D Shape–Height Transform core (theory docs: SHT_Draft, SHT_V1).
//!
//! For f in class C (single global minimum m, strictly monotone on
//! each side, f → +∞ both ends), at height h the level set is one
//! interval [a(h), b(h)]:
//! - area:   A(h) = ∫_a^b (h − f(x)) dx
//! - moment: M(h) = ∫_a^b x·(h − f(x)) dx
//!
//! Lemma 1 (doc): A'(h) = b − a =: W (width),
//! M'(h) = (b² − a²)/2.
//! Corollary 1: W = A', C = M′/A′ (center), a = C − W/2,
//! b = C + W/2. SHT determines all horizontal intersections.
//! V1 §5: roots are endpoints at h = 0; tangents via the
//! reconstructed inverse branches; curvature follows from f, f′.
//!
//! Everything here is verified numerically against closed forms
//! (parabola fixtures) in the unit tests below.

/// Trapezoidal integral of `g` over `n` uniform panels on [lo, hi].
pub fn trapz(g: impl Fn(f64) -> f64, lo: f64, hi: f64, panels: usize) -> f64 {
    assert!(panels > 0, "need at least one panel");
    let dx = (hi - lo) / panels as f64;
    let mut total = 0.5 * (g(lo) + g(hi));
    for i in 1..panels {
        total += g(lo + i as f64 * dx);
    }
    total * dx
}

/// Area A(h) by direct integration between known endpoints.
pub fn area_at(f: impl Fn(f64) -> f64, h: f64, a: f64, b: f64) -> f64 {
    trapz(|x| (h - f(x)).max(0.0), a, b, 4096)
}

/// First moment M(h) by direct integration between known endpoints.
pub fn moment_at(f: impl Fn(f64) -> f64, h: f64, a: f64, b: f64) -> f64 {
    trapz(|x| x * (h - f(x)).max(0.0), a, b, 4096)
}

/// Central finite-difference derivative.
pub fn deriv(g: impl Fn(f64) -> f64, h: f64, step: f64) -> f64 {
    (g(h + step) - g(h - step)) / (2.0 * step)
}

/// Width from the area derivative (Lemma 1a): W(h) = A'(h).
pub fn width_from_area(f: impl Fn(f64) -> f64, h: f64, a: f64, b: f64) -> f64 {
    deriv(|t| area_at(&f, t, a, b), h, 1e-4)
}

/// Center from the derivative ratio (Corollary 1): C(h) = M'(h)/A'(h).
pub fn center_from_moments(f: impl Fn(f64) -> f64, h: f64, a: f64, b: f64) -> f64 {
    let da = deriv(|t| area_at(&f, t, a, b), h, 1e-4);
    let dm = deriv(|t| moment_at(&f, t, a, b), h, 1e-4);
    dm / da
}

/// Recovered endpoints (Corollary 1): a = C − W/2, b = C + W/2.
pub fn recover_endpoints(width: f64, center: f64) -> (f64, f64) {
    (center - width / 2.0, center + width / 2.0)
}

/// Linear-interpolation lookup of an inverse branch: given sampled
/// (h, x) pairs with strictly increasing h, return x at height h.
pub fn invert_branch(branch: &[(f64, f64)], h: f64) -> Option<f64> {
    if branch.len() < 2 {
        return None;
    }
    for pair in branch.windows(2) {
        let ((h0, x0), (h1, x1)) = (pair[0], pair[1]);
        if (h0 <= h && h <= h1) || (h1 <= h && h <= h0) {
            let t = if (h1 - h0).abs() < f64::EPSILON {
                0.0
            } else {
                (h - h0) / (h1 - h0)
            };
            return Some(x0 + t * (x1 - x0));
        }
    }
    None
}

/// Roots of f(x) = alpha via inverse branches: x = b(h=alpha) on the
/// right branch, x = a(h=alpha) on the left (V1 §5.1).
pub fn roots_via_branches(
    left: &[(f64, f64)],
    right: &[(f64, f64)],
    alpha: f64,
) -> (Option<f64>, Option<f64>) {
    (invert_branch(left, alpha), invert_branch(right, alpha))
}

/// Tangent slope f'(x) at a point on a monotone branch, via the
/// inverse-function theorem: dx/dh from the branch, f' = 1/(dx/dh).
pub fn tangent_from_branch(branch: &[(f64, f64)], h: f64) -> Option<f64> {
    let step = 1e-5;
    let x0 = invert_branch(branch, h)?;
    let x1 = invert_branch(branch, h + step)?;
    let dxdh = (x1 - x0) / step;
    if dxdh.abs() < 1e-12 || !dxdh.is_finite() {
        return None;
    }
    Some(1.0 / dxdh)
}

/// Curvature of a graph y = f(x) (V1 §5.3): κ = |f''|/(1+f'²)^{3/2}.
pub fn graph_curvature(deriv1: f64, deriv2: f64) -> f64 {
    if !deriv1.is_finite() || !deriv2.is_finite() {
        return f64::NAN;
    }
    deriv2.abs() / (1.0 + deriv1 * deriv1).powf(1.5)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// f(x) = x²: level h has a = −√h, b = +√h,
    /// A(h) = 4h^{3/2}/3, M(h) = 0 by symmetry.
    fn parabola(x: f64) -> f64 {
        x * x
    }

    fn endpoints_parabola(h: f64) -> (f64, f64) {
        (-h.sqrt(), h.sqrt())
    }

    #[test]
    fn area_matches_closed_form() {
        for h in [0.25, 1.0, 4.0] {
            let (a, b) = endpoints_parabola(h);
            let got = area_at(parabola, h, a, b);
            let want = 4.0 * h.powf(1.5) / 3.0;
            assert!((got - want).abs() < 1e-6, "h={h} got={got} want={want}");
        }
    }

    #[test]
    fn lemma1_width_is_area_derivative() {
        for h in [0.5, 1.0, 2.0] {
            let (a, b) = endpoints_parabola(h);
            let w = width_from_area(parabola, h, a, b);
            assert!((w - 2.0 * h.sqrt()).abs() < 1e-3, "h={h} w={w}");
        }
    }

    #[test]
    fn corollary1_recovers_endpoints() {
        for h in [0.5, 1.0, 3.0] {
            let (a_true, b_true) = endpoints_parabola(h);
            let w = width_from_area(parabola, h, a_true, b_true);
            let c = center_from_moments(parabola, h, a_true, b_true);
            assert!(c.abs() < 1e-3, "center should vanish by symmetry, got {c}");
            let (a, b) = recover_endpoints(w, c);
            assert!((a - a_true).abs() < 1e-3, "a: {a} vs {a_true}");
            assert!((b - b_true).abs() < 1e-3, "b: {b} vs {b_true}");
        }
    }

    #[test]
    fn injectivity_distinguishes_scalings() {
        // f(x) = x² vs g(x) = 2x²: same shape class, different SHT.
        // Closed form for c*x² at height 1: A = 4/(3√c), so
        // A_f(1) = 4/3 and A_g(1) = 4/(3√2) ≈ 0.9428.
        let (a, b) = endpoints_parabola(1.0);
        let a_f = area_at(parabola, 1.0, a, b);
        let s = 0.5f64.sqrt();
        let a_g = area_at(|x| 2.0 * x * x, 1.0, -s, s);
        assert!((a_f - 4.0 / 3.0).abs() < 1e-6);
        assert!((a_g - 4.0 / (3.0 * 2.0f64.sqrt())).abs() < 1e-6);
        assert!((a_f - a_g).abs() > 0.3, "SHT must separate the scalings");
    }

    #[test]
    fn roots_via_inverse_branches() {
        // f(x) = (x-1)² + 2, minimum 2 at x = 1. Roots of f = 3
        // are x = 0 and x = 2 exactly.
        let hs: Vec<f64> = (0..=40).map(|i| 2.0 + i as f64 * 0.1).collect();
        let left: Vec<(f64, f64)> = hs.iter().map(|&h| (h, 1.0 - (h - 2.0).sqrt())).collect();
        let right: Vec<(f64, f64)> = hs.iter().map(|&h| (h, 1.0 + (h - 2.0).sqrt())).collect();
        let (l, r) = roots_via_branches(&left, &right, 3.0);
        assert!((l.unwrap() - 0.0).abs() < 1e-9);
        assert!((r.unwrap() - 2.0).abs() < 1e-9);
    }

    #[test]
    fn tangent_via_inverse_theorem() {
        // Same f: f'(2) = 2. Branch slope there: db/dh = 1/2.
        // Grid 0.001: linear-interpolation error scales with the
        // grid spacing, so the coarse 0.01 grid misses 1e-3.
        let hs: Vec<f64> = (0..=2000).map(|i| 2.0 + i as f64 * 0.001).collect();
        let right: Vec<(f64, f64)> = hs.iter().map(|&h| (h, 1.0 + (h - 2.0).sqrt())).collect();
        let slope = tangent_from_branch(&right, 3.0).unwrap();
        assert!((slope - 2.0).abs() < 1e-3, "slope={slope}");
    }

    #[test]
    fn curvature_parabola_vertex_is_two() {
        // f = x²: f'(0) = 0, f'' = 2 → κ = 2.
        assert!((graph_curvature(0.0, 2.0) - 2.0).abs() < 1e-12);
        assert!(graph_curvature(f64::NAN, 1.0).is_nan());
    }
}
