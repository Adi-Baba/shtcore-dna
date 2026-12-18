# SHT-DNA: the geometric model, what it claims, and what survives

> **Archive note (legacy removal):** This report records the pre-retirement
> Gaussian/batch implementation and its historical findings. Those modules
> are no longer executable; current analysis uses the paper tube-section
> pipeline documented in `helical-pipeline.md`.

A paper-style record of the DNA model as implemented in this
crate: definitions, formulas, where the implementation departs
from the theory documents, and — for every load-bearing claim —
whether it tested true, false, or untestable. Status labels are
part of the text, not an appendix. No claim here exceeds what
the cited test or proof supports.

## Correction to earlier completion claims

Earlier session summaries used "done" and "complete" for scoped
deliverables: the 39-file port, parity against legacy outputs,
and each prespecified validation. That wording overstated the
situation twice over: (1) the 1D SHT core itself was never built
until the `sht1d` phase — the port had jumped straight to 3D
tubes; (2) "validation exhausted" covered only in-hand data,
while the Lp law and wrapped-DNA geometry were never tested at
all. This paper states the full scope, including the holes.
"Done" below always names its scope.

## 1. What SHT-DNA claims

Two separable layers (theory sources: `../SHT_DNA/TxT/`):

- **(a) Geometric machinery.** A duplex is a tube around a
  centerline; horizontal slices yield area/centroid/second-moment
  signatures; from these come twist, writhe-like, and sigma
  profiles plus per-slice shape descriptors. Injectivity theorems
  cover idealized tubes; the 1D core (Draft, V1) is exact math.
- **(b) Physical interpretation.** Descriptors as flexibility
  measures; the legacy writhe as physical writhe; a
  persistence-length scaling law; nucleosome-energetics
  calculators.

This paper's verdict, stated up front and defended below:
**(a) is implemented and validated where testable; (b) failed
every test with data behind it, and its one untested claim
needs a wet lab.**

## 2. The model

### 2.1 One-dimensional core (`src/sht1d.rs`)

For f in class C (single global minimum m, strictly monotone
each side, f → +∞ both ends), at height h the level set is one
interval [a(h), b(h)]:

- Area: A(h) = ∫ₐᵇ (h − f(x)) dx
- Moment: M(h) = ∫ₐᵇ x·(h − f(x)) dx

Lemma 1 (doc): A′(h) = b − a =: W (width),
M′(h) = (b² − a²)/2. Corollary 1: W = A′, center C = M′/A′,
endpoints a = C − W/2, b = C + W/2. SHT determines every
horizontal intersection; inverse branches reconstruct f
(injectivity); roots are endpoints at h = 0 (V1 §5.1); tangents
follow from the inverse-function theorem on the branches
(V1 §5.2); graph curvature κ = |f″|/(1+f′²)^{3/2} (V1 §5.3).

Status: IMPLEMENTED + VERIFIED against parabola closed forms
(7 unit tests: A(h) = 4h^{3/2}/3, endpoint recovery, scaling
separation f=x² vs g=2x², exact roots ±1, tangent 2.0,
vertex curvature 2.0).

### 2.2 Slices and moments (`src/sht/slice.rs`)

Adaptive centers: `min(requested, max(10, floor(axial_len)))`
bin midpoints (legacy convention, verified byte-identical
behavior on 318 verdict structures). Gaussian-weighted
per-strand centroids (kernel 3.4 Å) about the PCA or
Theorem-5 axis; transverse frame from the axis; per-strand
central second moments + skewness; combined (both-strand)
centroid; **total** second moments about the combined
centroid (`total_moments`).

Departure from theory, disclosed: the documents define slicing
as true tube–plane intersection with connected-component
tracking (K(h) births/mergers). This implementation uses
Gaussian kernels and assumes one duplex cross-section per
slice, with known strand assignment. Consequence, measured:
on wrapped DNA every slice mixes several turns (99/99 slices
mixed on 4 nucleosomes vs 0 on straight controls) and the
pipeline output is artifact, not measurement. The model is
therefore valid for extended duplexes only. K(h) component
tracking is NOT implemented — the single largest open
implementation gap.

Second departure, disclosed: the documents define Q(h) as RAW
second moments (∑∫∫x², no centering); this codebase and the
legacy code use CENTRAL moments about the combined centroid.
Central is translation-invariant (arguably a fix: raw Q mixes
centroid position into the anisotropy angle); on
axis-centered symmetric slices both coincide. Documented in
`THEORY_GAPS.md`; legacy parity kept deliberately.

### 2.3 Per-slice descriptors (`src/sht/descriptors.rs`)

- Breathing: β = (A − mean(A))/mean(A), radial area fluctuation.
- Curvature: κ = ‖d²C/dh²‖ via non-uniform finite differences.
- Eccentricity: ε = √(1 − λmin/λmax) of the 2×2 second-moment
  tensor, guarded for degenerate slices.
- Roughness: ω = ‖S‖, norm of the total skewness vector
  (SUM over strands, matching the doc's aggregate signature
  §2.2 — not a weighted mean).

Provenance warning, stated plainly: β/ε/ω as named
descriptors are legacy-code inventions, not theory-doc
definitions (the docs define 1D curvature and the aggregate
Q, not these per-slice DNA quantities). Their meaning is
therefore established only by the tests below — and the
flexibility tests failed them (Sections 4.1–4.3). Only
curvature survived, as a bending measure (§4.4).

### 2.4 Twist: two estimators, kept separate (`src/sht/twist.rs`)

- Centroid twist: angle of the inter-strand centroid vector.
- Moment twist: anisotropy angle ψ = atan2(2Qxy, Qxx−Qyy),
  helical phase θ = ψ/2, twist density ρ = 1/(4π)·dψ/dh
  (doc §7.3, with its stated dh/ds ≈ 1 approximation).
- The θ = ψ/2 relation is derived in the doc for the ideal
  helix only. On distorted duplexes the two estimators
  legitimately disagree (e.g. 1BNA: 1.07 vs 0.95 turns).
  Order-of-operations rule, load-bearing: unwrap ψ FIRST,
  then halve — halving the wrapped signal destroys the
  winding (caught by test, documented).
- Legacy deviation: moment twist previously vectored through
  per-strand *central* sums (no strand-separation term);
  the core uses total moments about the combined centroid,
  matching the doc's aggregate Q (which includes the 2R²
  separation term, §4.1). Intentional; legacy parity
  explicitly not claimed here.

### 2.5 Writhe: proxy and integral (`src/sht/writhe.rs`)

- Legacy axis-centroid winding is ORIGIN-DEPENDENT by
  construction (synthetic test: 1 turn → 0 on origin shift).
  It is labeled `legacy_*` everywhere and never called
  physical writhe.
- True Gauss double integral over the reconstructed
  centerline, O(N²), coordinate-free. Validated on the
  planar circle (writhe ≈ 0).
- On wrapped DNA both are meaningless (see scope, §3.2):
  the centerline collapses to the superhelix axis.

### 2.6 Supercoiling density (`src/sht/sigma.rs`)

Tw0 = Nbp/10.5 (B-DNA repeat convention); local
σ(h) = (ρ_twist + ρ_link − ρ0)/ρ0; global σ from the
interior-window (10%–90%) mean density times the full span
(legacy convention, verified to match). Interior totals
exist because edge slices carry one-sided kernel support.

### 2.7 Axes (`src/geom/axis.rs`)

PCA (max projected variance; legacy behavior) and a
Theorem-5-style rotation-maximizing search (max total
variation of unwrapped ψ). The doc's raw objective
(max ∫[(Qxx−Qyy)² + 4Qxy²]) is degenerate as a maximizer:
a transverse slicing scores 2.17M vs 32K for the true
axis on the ideal helix, because it rewards large moments
rather than coherent rotation. The normalized-coherence
variant cannot separate a long thin streak from two
rotating blobs either. Rotation path separates cleanly
on the ideal helix (22.9 vs 0.14) but selects a tilted
axis on real duplexes (42° off on 102D), where the
estimators diverge and Gauss writhe blows up — oblique
slicing breaks strand-weight symmetry and manufactures
centerline winding. PCA remains the default; anisotropy
search is experimental and flagged as such.

## 3. Validation (all prespecified before outcomes)

### 3.1 Port parity vs legacy (39 scripts → 39 binaries, Python-free)

Full-cohort cross-check, 3,507 of 3,519 INCLUDED structures;
12 skipped with named reasons (8 sub-4-slice degenerate,
3 missing all B-factors, 1 two-atom structure).

| Metric | Pearson | Spearman | Abs-dev p50 | Abs-dev p99 |
|---|---|---|---|---|
| mean_omega | 1.0000 | 1.0000 | rel 0.0% | rel 0.0% |
| twist_centroid | 0.9996 | 0.9994 | 0.009 | 0.21 |
| twist_moment | 0.8719 | 0.8349 | 0.24 | 1.74 |
| legacy_writhe | 0.8472 | 0.53 | 0.004 | 0.79 |
| relaxed_twist | 1.0000 | 0.9998 | 0.00 | 0.00 |
| sigma_global | 0.9477 | 0.9624 | 0.008 | 0.80 |
| valid_slices | 1.0000 | 1.0000 | 0 | 1 |

(Twist_moment divergence is the intentional central-vs-sum
deviation of §2.4, not a regression. Legacy writhe agrees in
absolute value; rank correlation on near-zero values is
meaningless noise.)

### 3.2 Flexibility proxies: all falsified

- **Amendment A** (crystal B-factors, 193 groups): group
  Spearman(omega, B) = **−0.146**, CI **[−0.283, −0.001]**.
  FALSIFIES the prespecified positive direction.
  (`results/amendment-a.md`; new-core reproduction
  bit-identical: max abs dev 0.000000 on all 318.)
- **Amendment B** (NMR ensemble RMSD, 73 groups):
  Spearman = **−0.024**, CI **[−0.232, 0.204]**.
  FALSIFIES independently. (`results/amendment-b.md`.)
- **Amendment C** (within-ensemble local coupling, 92
  structures): 16/92 positive, sign p = 1.0, median rho =
  **−0.204**, CI **[−0.266, −0.137]**. The CI lies entirely
  below zero — stronger evidence against the prespecified
  positive direction than a null result. FALSIFIES.
  (`results/amendment-c.md`.)

### 3.3 Helical handedness: SUPPORTS

Twist sign vs depositor-asserted conformation
(title/keywords, hand-audited, pilot/confirmatory split):

| Set | n (confirmatory) | With prediction | One-sided sign p |
|---|---|---|---|
| Z-DNA (expect neg) | 12 | 12 | 0.00024 |
| B-DNA (expect pos) | 28 | 28 | 3.7e-09 |
| A-DNA (expect pos, secondary) | 46 | 44 | 1.5e-11 |

Against-prediction cases named, not hidden: 1A8W (−0.835),
1D24 (−0.349) — both lesion/modified duplexes.
(`results/helical-handedness.md`.)

### 3.4 Protein-induced bending: SUPPORTS

Per-structure mean curvature, complexed (n=2869) vs free
(n=638), frozen entity-poly label rule. Difference of
medians (complexed − free) = **+0.019**, 95% CI
**[0.015, 0.023]** — entirely above zero. Secondary
(max curvature, 20–50 nt window): **+0.052**,
CI **[0.037, 0.067]**. Effect: medians 1.11x (mean),
1.19x (windowed max). Non-contact crystal packing dilutes
the effect, so the true contact effect is likely larger.
(`results/protein-bending.md`.)

### 3.5 Nucleosome writhe: NOT TESTED (scope limitation, prespecified gate)

A prespecified slice-purity gate stopped the test before any
writhe comparison: 99/99 slices mixed on 4 nucleosomes
vs 0 mixed on straight controls. Per §2.2, Gaussian-kernel
slicing is invalid for wrapped DNA. No threshold test was
run; running it would have laundered an artifact into a
result. (`results/nucleosome-writhe.md`.)

## 4. Standing, dead, and open

STANDS (tested): port parity with legacy; twist sign =
handedness (Z/B/A); curvature detects protein-induced
bending; 1D SHT core identities; Jacobi/unwrap/parity
machinery (50+ unit tests).
STANDS (untested math): injectivity theorems; ideal-helix
closed forms; Theorem-5 definition (raw objective shown
degenerate as a maximizer).
DEAD: omega-as-flexibility (A, B, C); legacy writhe as
physical writhe (origin-dependent by construction);
coordinate-invariant local sigma (the φ term depends on
frame origin).
OPEN, needs wet lab: the persistence-length scaling law and
any nucleosome-energetics claim — no matched outcome data
exists, and none is manufactured here.

The one experiment that matters: sequence-matched solution
persistence lengths for the v3 cohort (193 sequence-pair
groups, 20–50 bp, frozen eligibility + linkage protocol in
sibling `docs/cohort-v3.md`: exact combined-sequence join,
group-level association vs a no-SHT baseline, falsification
rule fixed). Until then the Lp law is neither validated nor
falsified. Everything testable with in-hand data has been
tested; what remains is listed above, not hidden.
