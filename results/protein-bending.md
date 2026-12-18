# Protein-induced bending: verdict SUPPORTS (prespecified test)

Question: does SHT centerline curvature detect protein-induced DNA
bending? Frozen protocol in `docs/protein-bending.md` (labels,
primary/secondary, falsification rule). Pure geometry — no
flexibility claim.

## Data

- 3,507 analyzed structures (chunked full-cohort run, final
  binary): 2,869 protein-complexed, 638 DNA-only, 0 unlabeled.
- 12 skipped with named reasons (8 sub-4-slice degenerate,
  3 missing all B-factors, 1 two-atom structure) — same
  engine-limitation skips as the parity run, documented in
  `results/full-parity.md`.

## Result

| Test | Diff (complexed − free) | 95% bootstrap CI | Verdict |
|---|---|---|---|
| Primary: mean curvature | +0.0190 | [0.0147, 0.0233] | SUPPORTS |
| Secondary: max curvature, 20–50 nt | +0.0517 | [0.0373, 0.0671] | SUPPORTS |

Medians for scale: mean curvature 0.189 (complexed) vs 0.170
(free), ratio 1.11x; windowed max 0.330 vs 0.278, ratio 1.19x.

## Reading

Modest, consistent, and entirely above zero on both the
length-robust primary and the length-windowed secondary. SHT
curvature detects protein-induced bending. Known dilution:
non-contact crystal-packing proteins count as "complexed",
which biases toward zero — the true contact effect is likely
larger. No confounder adjustment beyond the length-windowed
secondary; length distributions reported in the protocol.

## Scope honesty

This validates the curvature descriptor as a bending measure.
It says nothing about flexibility (A/B/C falsified and stay
falsified), writhe, or Lp. One more geometric brick, not a
mechanical claim.

Historical reproduction used the retired `batch`/`bendtest` binaries. Those
raw outputs are preserved under `results/archive-legacy/`; this workflow is
not part of the current paper-only executable surface.
Label rule (`_entity_poly.type` contains "polypeptide") is
code, not judgment: regenerate with the scan in the goal
trail if needed.
