# SHT-DNA validation report (consolidated)

> **Historical report:** Sections referring to the former Gaussian/batch
> implementation are retained for provenance. The current executable surface
> is the paper tube-section CLI and library.

Date: 2026-11-16. Codebase: `shtdna-core` (this repo), ported and
re-derived from the 39-script Python workspace (`sht-dna-rust`,
Python-free Rust port). This document states what was tested,
what passed, what failed, and what remains open — with numbers,
not adjectives.

## 1. What SHT-DNA claims

Two separable layers (theory docs in `../SHT_DNA/TxT/`):

- **(a) Geometric machinery.** Slice a duplex by height planes;
  per-slice area/centroid/second-moment/skewness invariants;
  twist estimators (centroid-vector angle, second-moment
  anisotropy angle `θ = ψ/2`); writhe-like axis-centroid winding;
  supercoiling density `σ = (Tw + Wr − Tw0)/Tw0`. Injectivity
  theorems for idealized tubes are clean mathematics.
- **(b) Physical interpretation.** `omega_roughness` as a
  flexibility measure; writhe-proxy as physical writhe;
  a persistence-length scaling law `Lp = 0.89·(1−η)^−1.55`;
  nucleosome-energy scenarios.

This report validates (a) as geometry and falsifies (b) everywhere
data existed to test it.

## 2. Port parity (new core vs legacy implementation)

39 Python scripts → 39 real Rust binaries, zero Python, zero
dependencies. Full-cohort cross-check: 3,507 of 3,519 INCLUDED
structures analyze; 12 skipped with named reasons (8 sub-4-slice
degenerate profiles — intentional hardening; 3 missing all B-factors;
1 two-atom structure correctly rejected).

| Metric | Pearson | Spearman | Abs-dev p50 | Abs-dev p99 |
|---|---|---|---|---|
| mean_omega | 1.0000 | 1.0000 | rel 0.0% | rel 0.0% |
| twist_centroid | 0.9996 | 0.9994 | 0.009 | 0.21 |
| twist_moment | 0.8719 | 0.8349 | 0.24 | 1.74 |
| legacy_writhe | 0.8472 | 0.53 | 0.004 | 0.79 |
| relaxed_twist | 1.0000 | 0.9998 | 0.00 | 0.00 |
| sigma_global | 0.9477 | 0.9624 | 0.008 | 0.80 |
| valid_slices | 1.0000 | 1.0000 | 0 | 1 |

Details and skip inventory: `results/full-parity.md`.
Porting caught and fixed 9 real bugs (Jacobi rows-vs-columns,
unwrap-then-halve order, weighted-vs-sum skewness, Gaussian-tail
validity gate, edge-inclusive vs bin-midpoint centers,
interior-window totals, `;`-text tokenization, entity-polymer
chain discovery, residue-count minimum) — each with a regression
test. Twist_moment divergence is intentional: the new core
computes total second moments about the combined centroid
(theory-doc §4.1 includes the strand-separation term);
legacy sums per-strand central moments.

## 3. Flexibility proxies: all falsified (prespecified)

Cohort v3: 318 X-ray structures, 193 sequence-pair groups
(X-ray only, resolution ≤ 2.5 Å, combined length 20–50, both
chains mapped). Frozen rule in sibling `docs/cohort-v3.md`.

**Amendment A — crystal B-factors.** Group Spearman(roughness,
B) = −0.151 legacy / −0.146 new core, CI ≈ [−0.29, −0.00];
adjusted ≈ −0.04. Direction prespecified positive.
Verdict: FALSIFIED. (`results/amendment-a.md`;
reproduced bit-identically on the new core.)

**Amendment B — NMR ensemble RMSD.** 92 mapped NMR structures
(≥5 models; 51 single-/few-model deposits excluded),
73 groups. Group Spearman(roughness, RMSD) = −0.024, CI
[−0.232, 0.204]; adjusted +0.04. Verdict: FALSIFIED,
independently of A. (`results/amendment-b.md`.)

**Amendment C — within-ensemble coupling.** Per-nucleotide SHT
roughness vs per-nucleotide RMSD, per-structure Spearman,
one-sided sign test over 92 structures plus median-rho
bootstrap CI. Result: 16/92 positive, sign p = 1.0, median
rho = −0.20, CI [−0.27, −0.14]. Verdict: FALSIFIED — and the
CI excludes zero on the negative side, which is stronger
evidence against the prespecified positive direction than a
null result. A post-hoc look shows terminal fraying
(low-omega, high-RMSD ends) vs kinked interiors
(high-omega, low-variance middles); recorded as hypothesis
only. (`results/amendment-c.md`.)

What died: `omega_roughness` as a flexibility measure, at
group level (A, B) and local level (C). What did not die:
the geometric machinery — none of A/B/C touch twist,
writhe, or sigma as geometric quantities.

## 4. Helical math validation: handedness recovered (prespecified)

Twist sign vs depositor-asserted conformation (title/keywords,
hand-audited; exclusions published; 11-structure pilot held
out of all tests). Frozen protocol in
`docs/helical-handedness.md`.

| Set | n (confirmatory) | With prediction | Sign p |
|---|---|---|---|
| Z-DNA, expect negative | 12 | 12 | 0.00024 |
| B-DNA, expect positive | 28 | 28 | 3.7e-09 |
| A-DNA, expect positive (secondary) | 46 | 44 | 1.5e-11 |

Verdict: POSITIVE RESULT. The twist estimator recovers helix
handedness on real crystal structures. Two against-prediction
cases (1A8W, 1D24 — both lesion/modified duplexes) are named in
the report. (`results/helical-handedness.md`.)

Per-bp twist magnitude (descriptive, NOT a pass/fail test —
end effects and short fragments confound it): B median 0.093
(canonical 0.095), A median 0.081 (canonical 0.091), Z median
−0.055 (canonical −0.083). Sign is robust; magnitude is
attenuated, most in Z — consistent with short-fragment edge
effects, not pursued as a claim.

## 5. Standing and dead (honest ledger)

STANDS (tested): port parity with legacy; twist sign =
handedness (Z/B/A); twist magnitude ordering (descriptive);
Jacobi/unwrap/parity-machinery correctness (46 tests).
STANDS (untested, math only): injectivity theorems, ideal-helix
formulas, Theorem-5 axis definition (raw objective shown
degenerate as a maximizer — documented in
`docs/THEORY_GAPS.md`).
DEAD: omega-as-flexibility (A, B, C); legacy writhe as physical
writhe (origin-dependent by construction); coordinate-invariant
local sigma (the φ term depends on frame origin).
OPEN, needs wet lab: the persistence-length scaling law and any
nucleosome-energetics claim — no matched outcome data exists,
and none is manufactured here.

## 6. Addendum: the 1D SHT core itself (implemented after this report)

The namesake transform was never built — the port jumped straight
to 3D tubes. Closed now: `src/sht1d.rs` implements area/moment
integration, Lemma 1 (width/center from derivatives), Corollary 1
(endpoint recovery), inverse-branch reconstruction, roots
(V1 §5.1), tangents via the inverse-function theorem (V1 §5.2),
and graph curvature (V1 §5.3), all verified against parabola
closed forms (7 tests). Two gaps remain open: K(h)
component tracking (needed for wrapped/branched geometries —
see the nucleosome scope limitation) and the raw-vs-central Q
question (documented in `docs/THEORY_GAPS.md`, decided for
central + legacy parity).

## 7. The one experiment that matters

Sequence-matched solution persistence lengths for the v3
cohort (193 sequence-pair groups, 20–50 bp, frozen eligibility
in sibling `docs/cohort-v3.md` + prespecified linkage
protocol: exact combined-sequence join, group-level
association vs a no-SHT baseline, falsification rule fixed).
Grant the assay, run the linkage, accept the verdict. Until
then, the Lp law stays untested — neither validated nor
falsified. Everything testable with in-hand data has been
tested; what remains is listed above, not hidden.

## 8. Addendum: K(h) tube-section slicing CLOSED (2026-11-16)

The §6 gap is closed. `src/sht/section.rs`: per-slice
single-linkage connected-component segmentation (union-find,
deterministic, adaptive 2.5× median-NN threshold) + greedy
nearest-centroid cross-height tracking. `src/sht/writhe.rs`:
discrete Gauss writhe (edge-vector discretization, no
wraparound). Fixtures (`tests/tube_sections.rs`): straight ideal
duplex (21 bp — 2 clean threads, ≥99% tracking) and wrapped
coiled coil (R=42 Å, pitch 24 Å/turn, ~1.64 turns, 129 C4'/strand
— multi-pass fraction exceeds straight by > 0.5). Writhe checks
on residue-ordered polylines, all green: Δ = wrapped − straight
control matches dense centerline (−0.56 vs −0.43, bound 0.3);
Simpson-with-analytic-tangents cross-check agrees to 1e-6;
mirror antisymmetry exact; monotonic growth with turns with
Simpson agreement on the end-dominated short coil; Δ-convergence
< 0.2. Protocol `docs/tube-sections.md` + `results/amendment-d.md`:
absolute strand-vs-centerline agreement was unphysical (strand
writhe is local-winding-dominated, +3.97 on the straight control)
and linear scaling fails for open curves (end effects O(1)) —
both corrected before the green run, old buggy-integral numbers
discarded. Gates: 56 lib + all integration tests pass,
`clippy -D warnings` clean, `cargo fmt --check` clean.
What this proves: the slicing/tracking/writhe machinery is
correct geometry on synthetic ground truth. What it does NOT
prove: anything about real nucleosomes (explicitly out of scope;
the slice-purity gate already scoped real wrapped DNA out).
