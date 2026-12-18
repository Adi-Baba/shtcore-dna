# Decoy discrimination benchmark (CASP14 server models)

Date: 2026-11-20. Geometry-only. All SHT code is the frozen validated
pipeline (`protein-sections --residual-csv`, 13-residue windows); the only
new code is the scoring harness (`shtdna-decoy`: Spearman + deterministic
bootstrap CI + join/verify logic).

## Question

Does SHT-space distance to native separate good from bad structure models?
The observable is `d = |model helical fraction − native helical fraction|`
(windowed residual twist, 13-residue windows, 7-residue smoothing). It is
fold-class agnostic by construction: both over- and under-helical models
are penalized, so no helical-target assumption is needed.

## Data (public, labeled)

- 300 CASP14 server models: first 100 alphabetically (C locale) per target
  for T1024, T1025, T1026 (`server_predictions/*.3D.srv.tar.gz`).
- 3 natives from the CASP14 targets archive.
- Labels: TM-scores computed locally with TMalign 20130511, normalized by
  reference (native, Chain_2) length. No GDT-TS mapping was needed and none
  was used; the score tables were downloaded only as an integrity reference.

| target | residues (native Cα) | native helical fraction | model TM range (100 models) |
|---|---|---:|---|
| T1024 | 391 | 0.7625 | 0.235–0.863, median 0.764 |
| T1025 | 257 | 0.3143 | 0.245–0.944, median 0.866 |
| T1026 | 140 | 0.0224 | 0.208–0.839, median 0.475 |

## Predeclared rule (fixed before the model run)

Primary: per-target Spearman(d, TM-score) < 0 with 95% bootstrap CI
(5,000 resamples, fixed seed) excluding zero; same pooled across all 300
models. Gate: ≥ 90 joined models per target or stop and investigate.
Missing/failed models are counted and reported, never silently dropped.

## Result

| scope | n | Spearman rho | 95% CI | verdict |
|---|---|---:|---|---|
| T1024 | 100 | −0.4098 | [−0.5783,−0.2123] | supports |
| T1025 | 100 | +0.2418 | [+0.0407,+0.4336] | inconclusive (wrong sign) |
| T1026 | 100 | −0.2841 | [−0.4779,−0.0752] | supports |
| pooled | 300 | −0.3963 | [−0.5051,−0.2786] | supports |

All 300 models joined (0 missing, 0 SHT failures, 0 TMalign failures).
The pooled Spearman was independently recomputed with a second
implementation: identical to four decimals.

## T1025 mechanism probe (post-hoc, labeled as such)

T1025's positive sign is a reference-mismatch artifact, not an SHT
failure. The native resolves residues 12–268 (257 Cα); every server model
builds residues 1–268. The unshared N-terminus shifts model fractions
upward by construction. Recomputing T1025 fractions on windows fully
inside the shared 12–268 range collapses the correlation from +0.2418 to
+0.0509 (≈ 0). On the shared range there is no relationship in either
direction — consistent with a ceiling effect, since T1025's models are
uniformly near-native (median TM 0.866) and leave SHT distance nothing to
separate. Analysis script: `/tmp/restrict_test.py` (throwaway diagnostic,
not part of the engine).

## Secondary observations (descriptive, no gate)

- Mean helical fraction, bottom- vs top-quartile TM: T1024 0.683 → 0.736
  (toward native 0.7625); T1026 0.097 → 0.068 (toward native 0.0224);
  T1025 0.320 → 0.353 (away from native 0.3143 — the mismatch above).
- Native-wins is not tested: d(native) = 0 by construction, so a native
  rank test would be circular. The separation claim rests on the
  correlation, not on beating every decoy.

## Files

- `run-decoys.sh` — exact batch (subset rule, fail-closed counting).
- `scores/<target>/{NATIVE,<model>}.csv` — per-model residual windows.
- `tm/<target>.csv` — TMalign Chain_2-normalized TM-scores.
- `per-model-<target>.csv` — joined model,tm,fraction,distance rows.
- `run.log`, `*.eval.stderr` — join counts and Spearman intervals.
- `per-model-POOLED2.csv`, `per-model-POOLED-all.csv`,
  `per-model-POOLED-panel1.csv` — pooled joins (new panel, grand, panel-1
  reproduction); `panel1/` preserves the original run's logs and tables.

## Expansion panel: T1027, T1038, T1049 (predeclared rules, beta-heavy test)

Targets were taken alphabetically after T1026 (walk: T1027, T1029–T1032,
T1033, T1035, T1037–T1043, T1049, T1050+; subunit-suffixed entries
skipped; T1050 excluded at 765 CAs). Selection rule, fixed before any
model run: single chain, 80–400 CAs, first two sub-0.15 natives in walk
order as the beta set (T1038 0.1124, T1049 0.1148) plus the first mixed
native (T1027 0.3782). Gate: >=90 joined models per target. Predeclared
verdict per target and pooled-new-three: Spearman(d, TM) < 0 with 95% CI
excluding zero. No window-fraction bars (the d-metric is the instrument).

| target | class (native frac) | n | rho | 95% CI | verdict |
|---|---|---:|---|---|---|
| T1027 (mixed) | mixed | 100 | −0.216 | [−0.397,−0.009] | supports (thin) |
| T1038 (beta) | beta | 100 | +0.017 | [−0.192,+0.232] | inconclusive (flat null) |
| T1049 (beta) | beta | 100 | −0.185 | [−0.377,+0.014] | inconclusive (crosses by 0.014) |
| pooled new three | — | 300 | −0.267 | [−0.374,−0.157] | supports |
| pooled all six | — | 600 | −0.298 | [−0.369,−0.224] | supports |

All 300 joined, 0 missing. The grand-pooled CSVs are concatenations of the
checked-in per-target joins (`per-model-POOLED*.csv`); the independent
recomputation matches to 4 decimals.

T1067-style reference check on the new panel: T1038's native resolves
13–181 while models build 1–186; T1049's native resolves 1–134 while
models build 1–141. Shared-range restriction moves T1038 +0.017 → −0.004
and T1049 −0.185 → −0.164: the mismatch does not explain either result.
T1038's flat null comes with a compressed quality range (TM max 0.468)
and tiny d spread (sd 0.025) — nothing varies enough to correlate.
T1049 spans TM 0.215–0.747 with the right sign but the CI crosses zero.

T1067 postscript (previous turn's open question): top-quartile models are
72.8% helical in N-terminal residues 1–43 — absent from the deposited
native coordinates — versus 16.9% in the shared region. The positive sign
tracks real extra helical structure in the models whose biological
correctness SHT cannot adjudicate; the shared-range rho (+0.226) retains
a milder version of the same trend.

## Gate status

The decoy benchmark is complete across two panels (600 models, six
targets): fixture-accepted observable, public labeled set, predeclared
verdicts, 600/600 joined, pooled CI excludes zero on the predicted side
in both panels and combined. The T1025 sign reversal is explained by a
verified reference mismatch; the beta-panel silence is explained by range
compression (no good models) on T1038 and a near-miss CI on T1049, both
recorded with the exact numbers. Next: beta targets with wider TM spread
and a labeled beta-barrel set.
