# Nucleosome Gauss-writhe validation (frozen protocol)

Question: does the true Gauss writhe recover the ~1.65 left-handed
wraps of nucleosomal DNA (expected: clearly negative, magnitude
order 1)? This would be the first real-data validation of the
writhe machinery (so far only tested on a synthetic circle).

## Phase 0 (diagnostic gate, prespecified)

SHT slicing assumes one duplex cross-section per slice. Wrapped
DNA may violate this: a plane can cut several turns, and the
Gaussian-weighted centroid then collapses toward the
superhelix axis, making twist/writhe meaningless. Before any
threshold test, check slice purity on nucleosome candidates:
for each slice, the contributing C4' atoms must come from
sequence-contiguous blocks (one block per strand).

- If slices are mixed across turns → STOP. Report a scope
  limitation (current SHT form does not apply to wrapped DNA;
  needs true tube-section analysis). No writhe test.
- If slices are clean single cross-sections → proceed to the
  threshold test below.

## Phase 1 (threshold test, only if gate passes)

- Set: nucleosome duplexes = depositor asserts nucleosome (title
  or keywords contain "nucleosome"; histone complex required),
  exactly-two-DNA-chains selected, analyzable by the frozen
  pipeline. Exclusions counted with reasons.
- Estimand: per-structure Gauss writhe turns (legacy proxy
  ignored for this test).
- Rule: median nucleosome Gauss writhe < -1.0 with bootstrap
  95% CI entirely below -1.0 (resamples 5000, seed 20261116,
  same machinery as Amendments A/B).
- Falsification: CI not entirely below -1.0, OR diagnostic
  gate fails (reported as scope limitation, not as a writhe
  value). Either way the outcome is recorded; a gate failure
  does NOT license running the threshold test anyway.

## Why this is safe to prespecify

The diagnostic outcome is unknown at freezing time. Both
branches end in a verdict (validated / scope-limited). No
branch permits silent data-dependent re-analysis.

## Current implementation status

The diagnostic and uncertainty rerun is now complete for ten structures plus
matched straight controls. The open differential values are converged but
positive, so the predeclared negative-sign test currently fails as a geometric
convention falsification. Direct polygon closure is not accepted: its
endpoint bridge changes the differential by an order of magnitude. The
negative expectation remains frozen until an independently documented
entry/exit or tangent closure maps deposited coordinates to the paper's
left-handed nucleosome convention.

The runner also records a Fuller/Maggs-style tangent-indicatrix diagnostic.
Its spherical-geodesic closure is mathematically appropriate for open curves,
but the current strand subtraction retains a branch-sized local-helical offset
and the centerline version is near zero. It is therefore evidence for an
additional branch/reference audit, not a replacement for the primary
differential estimator.

An explicit 40-step linear control-to-wrapped homotopy now unwraps the
indicatrix branch continuously from zero. It selects the same `k=+2` branch
for all ten structures (`−0.460` to `−0.036` turns), with no step jump above
`0.462` turns. This is a reproducible candidate closure result, but the
homotopy path must still be stress-tested before replacing the frozen
open-curve estimator.

That stress test is now complete for linear, quadratic, and smooth-step
coordinate schedules: all ten structures retain the same `k=+2` branch and
the same final value under each schedule. This removes a tested numerical
path-shape ambiguity but does not by itself change the primary estimator.

The required residue/slice bootstrap now includes a topology-preserving
homotopy residue-edge decomposition. The full-structure integer branch is
selected once, local spherical-area terms receive the distributed geodesic
closure contribution, and bootstrap resampling never reselects a branch on a
truncated open curve.
The resulting residue-edge intervals cross zero and remain broad, so this
solves branch bookkeeping but not residue-scale convergence; the negative
aggregate remains a structure-level result pending a physical closure model.

To test correlation rather than assume independent residue edges, the runner
also reports a 50%-chain overlapping-block interval.  Blocks retain the
full-chain branch and distributed closure term and are recentered on the
full-chain point estimate.  Their intervals are narrower but still cross zero
for every entry, so the homotopy estimator remains diagnostic-only.

Reference-direction sensitivity is now explicit in
`results/wrapped-nucleosome-reference-sensitivity.csv`.  Endpoint-displacement
and residue-oriented PCA-axis references give identical continuous wrapped
strand differentials for all ten entries; only the integer branch label is a
gauge choice.  The reconstructed-centreline values remain small and mixed,
so this audit removes reference-vector ambiguity without establishing a
biological writhe sign.

A smoother cubic Hermite entry/exit bridge was also tested at endpoint chord
handle lengths `0.5×`, `1×`, and `2×`.  Its strand estimate is scale-dependent
(one entry changes sign), while the reconstructed-centreline estimate is
unstable across roughly `−10.4…+11.7` turns.  It is therefore rejected as a
physical closure and retained only as a documented sensitivity control.

The four-point planar axis closure used for chromatin-array trajectories was
also tested with `1×/3×/10×` axial margins.  On isolated core-DNA chains it is
closure-dominated (`~21.8–28.0` strand turns) and its centreline values are
mixed (`−12.7…+9.7`), because the structures do not contain the linker
geometry that defines that construction.  It remains rejected for this panel.

The 7XX6 linker control also exposed a critical estimand sensitivity: its
trimmed-core strand differential is negative with the frozen nominal 10.5-bp
control but positive with an observed projected-phase control.  The production
nominal phase therefore remains frozen and explicitly reported; neither sign
is treated as a biological verdict until the physical closure and control
reference are jointly justified.
Interpolating continuously between those controls crosses zero near the
midpoint for every tested 7XX6 core window, confirming a control-model
transition rather than a branch discontinuity.
The seven-window crossing bootstrap is `0.4883` (95% CI `[0.4801,0.4947]`),
so the transition itself is reproducible even though it cannot choose the
physical reference phase.

The analytic wrap convention is now explicit: positive local B-DNA twist is
transported on a negative-pitch superhelix. Its midpoint centreline gives
negative writhe while the individual strand still contains positive local
helical writhe. This fixture is the sign reference; the deposited structures
still require an independent coordinate-frame mapping.
