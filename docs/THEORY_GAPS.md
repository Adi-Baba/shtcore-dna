# Theory gaps this implementation does NOT paper over

> **Archive note (legacy removal):** The legacy proxy, Gaussian slicer, and
> Gauss-integral modules referenced below were retired. These entries remain
> as historical gap analysis; they are not current API or CLI capabilities.

1. **Legacy writhe-proxy is origin-dependent.** `φ(h) = atan2(Y, X)`
   of the axis centroid is measured about an arbitrary projected-frame
   origin. Shifting the origin changes the winding number (synthetic
   test: 1 turn → 0). It is exposed only as `legacy_*` and never
   called writhe. The true Gauss integral lives in `writhe::gauss`.
2. **`θ = ψ/2` is ideal-helix-only.** The anisotropy angle rotates at
   twice the strand phase for a perfect double helix. For distorted
   duplexes the Q-tensor principal axis need not track strand phase.
   Both estimators are computed and reported separately; agreement on
   the synthetic ideal helix is a consistency check, not validation.
   Raw-vs-central Q: the document defines Q(h) as RAW second moments
   (sums of ∫∫x², no centering); this codebase and the legacy code use
   CENTRAL moments about the combined centroid. Central is
   translation-invariant (arguably a fix: raw Q mixes centroid
   position into the anisotropy angle); on axis-centered symmetric
   slices both coincide, which is why ideal-helix checks pass
   either way. Real off-center slices differ. Documented, not
   changed: legacy parity wins, and the twist tests pin the
   behavior.
3. **PCA axis ≠ Theorem-5 axis.** Legacy code uses PCA (max projected
   coordinate variance). Theorem 5 defines `ℓ*` as the maximizer of
   anisotropy energy `∫[(Qxx−Qyy)² + 4Qxy²]dh`. Both are implemented;
   the caller chooses explicitly.
   - The raw magnitude objective is degenerate: on the ideal helix a
     transverse slicing scores 2.17M vs 32K for the true axis (it
     rewards large slice moments, not coherence). The search therefore
     maximizes rotation path of unwrapped `ψ` instead, with the raw
     and normalized-coherence variants kept for reference.
   - Measured on real 102D: PCA gives twist 0.97/0.96 turns (estimators
     agree), Gauss writhe −0.02. Rotation-maximizing axis selects a
     42°-tilted axis where the estimators diverge (1.06 vs 1.39) and
     Gauss writhe blows up to −1.42 — oblique slicing breaks the
     strand-weight symmetry and manufactures centerline winding.
     PCA remains the default; anisotropy is experimental.
4. **Gaussian smoothing ≠ tube intersection.** The documented pipeline
   intersects a tube with planes and clusters components. This core
   uses Gaussian-weighted atomic moments around slice centers, which
   smooths across gaps and never segments components. Valid for
   duplexes with known strand assignment only.
5. **Relaxed twist is a convention.** `Tw0 = Nbp/10.5` with 10.5 as the
   B-DNA repeat. Interior-window extrapolation for >10 slices is a
   legacy choice, preserved and labeled.
6. **No biological claim ships with this crate.** Descriptors are
   geometry. Persistence-length, hydration, and nucleosome predictions
   require independent outcome data (see frozen protocols in the
   sibling workspace, not this crate).
