# shtdna-decoy

Decoy discrimination harness for the SHT tube-section engine. Scores
server-model backbones with the validated windowed residual-twist
observable and tests whether SHT-space distance to native tracks model
quality (TM-score) on labeled CASP sets.

- `src/lib.rs` — Spearman rank correlation with average ties (fails closed
  on constant/non-finite input), deterministic bootstrap CI via
  `shtdna::sht::bootstrap::paired_percentile_ci`, and the verdict rule.
- `src/bin/decoy-eval.rs` — joins per-model residual CSVs with a TM-score
  table and reports per-target and pooled Spearman intervals.

Geometry only: every input is coordinates; labels never enter the scores.
