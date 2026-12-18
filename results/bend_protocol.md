# Bend-detector validation protocol (frozen 2026-11-16, BEFORE held-out runs)

## Design set (exploratory, NOT counted)

1QN4 (TBP-TATA), 1CGP (CAP-DNA), 1AOI/1KX5 (nucleosome).
Observations driving the metrics: TBP shows a 2.4x central peak;
CAP shows a 3.4x peak; nucleosomes show sustained mean ~0.35 with
no single dominant kink. Cohort max_curvature is end-fray
dominated (p99 5.9), so raw max does NOT separate controls.

## Frozen metrics

- KINK signature (TBP-TATA, CAP-DNA): prominence =
  max/median of per-slice centerline curvature ≥ 2.0, AND peak
  slice inside the central 60% of the valid slice range.
- WRAP signature (nucleosome): mean_curvature ≥ 0.30
  (design values 0.35/0.36 vs cohort mean p90 0.303).

## Held-out test sets (fixed before running)

- TBP: 169D, 1AIS, 1D3U, 1D42, 1D68, 1CDW, 1JFI, 1VOL
- CAP: 2CGP, 1C95, 1KSE, 1ON5
- NUC: 1F66, 1KX3, 1KX4, 1P34, 1P3B

## Pass criteria

- TBP: ≥6 of 8 analyzable (exactly-2-DNA-chain selection must
  succeed; skips named, not counted), ≥75% of analyzable pass KINK.
- CAP: all analyzable pass KINK (≥3 analyzable or no claim).
- NUC: all 5 pass WRAP.

## Phase-2 outcome (recorded after runs)

- NUC WRAP: 5/5 PASS — criterion MET. Sustained mean curvature
  0.328–0.353 on held-out nucleosomes vs 0.30 threshold.
- TBP KINK: 4/8 — criterion (≥6/8) FAILED. Post-hoc autopsy:
  centrality clause unjustified (TATA-box position varies by
  construct; 1D3U peak at 6/67 sits at its 5'-TATA end);
  set mixed bound/archaeal/NC2-repressed/naked-DNA entries.
  Prominence signal real (bound entries 1.83–2.59) but the
  frozen binary rule was too strict for a heterogeneous set.
- CAP KINK: 3/4 (2CGP 1.78 central, just under 2.0) —
  criterion (all) narrowly FAILED.
- Consequence: kink stays a QUANTITATIVE score (prominence +
  location), not a binary claim. No threshold moved to pass.

## Phase 3: A-tract replication (frozen before running)

- Tract = ≥4 consecutive A or ≥4 consecutive T in either
  chain sequence (manifest v2 chain columns). Direction
  prespecified from textbooks: A-tract group shows HIGHER
  median max_curvature than no-tract group (intrinsic bend).
- Scope: X-ray only, seq_len ≤ 60 (limit end-fray noise and
  nucleosome contamination), both groups n ≥ 100 or no claim.
- Statistic: group medians + 5000-bootstrap 95% CI of the
  difference; pass = CI excludes 0 in the prespecified direction.
- Negative control: GC content matched descriptively; if groups
  differ in length distribution, report, do not adjust.

## Failure rules

- CAP peaks systematically off-center (as in design 1CGP peak at
  33/40) → centrality criterion fails honestly; report as
  crystal-packing/end bend, not a CAP kink. Do not move the goal.
- If chain selection fails on >2 TBP entries, report as
  applicability limit, not a verdict.
