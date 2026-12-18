# Protein-bend survey verdict: FAIL (no power, honestly reported)

Protocol: `results/protein_bend_protocol.md` (frozen before scoring).

## Scale

- 2864 contact-positive entries (Cα within 12 Å of DNA phosphorus).
- 452 nucleosome/histone entries excluded per protocol.
- 2411 scored, 0 skipped.

## Numbers

- Observed colocalization: 0.989. Mean null: 0.985. Diff +0.004.
- Paired-diff bootstrap CI95: [-0.008, 0.015].
- Required: +0.15 with CI excluding 0. FAIL by a mile.

## Why

The 12 Å Cα–P footprint covers nearly the whole duplex in most
complexes (median null 0.985). A peak is "in footprint" almost
wherever it lands. The test cannot discriminate — design failure,
not data failure. Protocol forbids post-hoc footprint tightening,
so no revised threshold is claimed.

| Family | n | Rate |
|---|---|---|
| other | 1780 | 0.987 |
| polymerase | 433 | 0.995 |
| transcription | 96 | 1.000 |
| restriction | 70 | 1.000 |
| TBP/TATA | 16 | 1.000 |
| recombination | 15 | 1.000 |
| CAP | 1 | 1.000 |

(Every family rate ≈ its null ≈ 1.0 — same power problem.)

## What survives

- Colocalization v2 (TBP family, tight TATA-box rule): PASS 10/12 —
  stands, unaffected; its footprints were sequence-defined, not
  distance-defined.
- Nucleosome WRAP 5/5: stands.
- Artifacts: `/tmp/footprints.csv` (contact map),
  `/tmp/survey_rows.csv` (per-entry peak/null/coloc/family),
  `/tmp/prof/*.csv` (2411 per-slice profiles).

## Honest next (not started, not claimed)

A powered survey needs a NARROW footprint (base-specific contacts
or groove-insertion residues), frozen before scoring, on entries
not used here. That is a new protocol, not a rescue of this one.
