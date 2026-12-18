# Amendment B result: SHT roughness vs NMR ensemble RMSD (v3-newcore)

Frozen protocol: sibling `docs/cohort-v3.md` Amendment B (prespecified
2026-11-16, before outcomes). New core ran the full chain
independently: mmCIF multi-model parse → Kabsch superposition onto
model 1 → per-nucleotide C4' RMSD averaged per structure → SHT
roughness on model 1 → grouped Spearman + 5,000 group-resample
bootstrap (seed 20261116).

## Eligibility realized

- 143 mapped NMR structures → **92 analyzed, 73 groups**.
- 51 excluded as `insufficient_models` (<5 deposited models;
  42 are single-model minimized averages with no ensemble
  information). Zero unreadable, zero analysis failures, zero
  missing-B skips (B not required here).
- Length window 20–50 combined held without loss (observed
  NMR range 22–46). 59 singleton groups, 10 pairs, 3 triples,
  1 quadruple — noisy but protocol-compliant.

## Result

| Estimate | Value |
|---|---|
| Group Spearman(roughness, RMSD) | **-0.0237** |
| 95% bootstrap CI (5,000 resamples) | **[-0.2318, 0.2044]** |
| Group Pearson | 0.0553 |
| Resolution+GC-style adjusted (length, GC, model count) | 0.0401 |

RMSD range 0.03–2.10 Å (median 0.78) — plausible ensemble spread.

## Sensitivity (structure-level, exploratory)

| Stratum | n | Spearman | 95% CI |
|---|---|---|---|
| <10 models | 19 | -0.203 | [-0.587, 0.300] |
| ≥10 models | 73 | +0.044 | [-0.190, 0.273] |

Neither stratum supports a positive association; both CIs
straddle zero. (Structure-level split is exploratory — the
prespecified unit is the group.)

## Verdict: FALSIFIED (second, independent)

Prespecified direction was positive (higher roughness → higher
ensemble RMSD). Observed group Spearman is -0.02 with a CI
firmly covering zero; covariate adjustment does not rescue it
(+0.04). This is independent of Amendment A: the outcome
(configurational spread across deposited models) shares no data
with refined B-factors. A pass here would not have erased the
Amendment A falsification; a fail here is a second, independent
one.

Reproduce: `cargo run --bin batch -- --manifest
../sht-dna-rust/results/cohort-v2/structure_manifest.csv
--method nmr --out /tmp/v3_nmr.csv --log-skips /tmp/nmr_skips.tsv`
(group count, skip log, and CSV are the frozen record; the
association numbers above are recomputed from that CSV).
Raw per-structure rows: `/tmp/v3_nmr2.csv`.
