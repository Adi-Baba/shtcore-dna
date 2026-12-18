# Bend-detector verdict (2026-11-16)

> **Historical report:** This bend cohort used retired section/pipeline code;
> it is retained for provenance and is not a current executable workflow.

Tool: `cargo run --offline --bin analyze -- <file.cif> [--chains A,B] [--csv profile.csv]`
per-slice `curvature` column = centerline curvature from validated
section centroids (`src/sht/section.rs` + `src/sht/pipeline.rs`).
Atlas: `results/archive-legacy/bend_cohort.csv` (3507 structures,
mean/max curvature). The raw atlas is archived and no longer an active
paper-pipeline data product.

## PASS — nucleosome WRAP, 5/5 held-out

Mean curvature 0.328–0.353 on 1F66/1KX3/1KX4/1P34/1P3B vs 0.30
threshold (design 1AOI/1KX5: 0.35/0.36). Sustained-wrap
signature validated. Real positive.

## PARTIAL — kink prominence is real, binary rule failed

Known-bent complexes show 1.8–3.9x peak/median curvature peaks
(TBP 1QN4 central 2.4x; CAP 1CGP 3.4x, 1C95/1KSE/1ON5 central
2.2–3.0x). But frozen binary criteria failed: TBP 4/8 (needed 6),
CAP 3/4 (needed all; 2CGP 1.78 just under 2.0). Causes: unjustified
centrality clause (TATA-box position varies by construct), mixed
bound/archaeal/repressed/naked entries. Kink stays a quantitative
score, not a binary claim. No threshold moved.

## FAIL — A-tract replication

Prespecified: X-ray, ≤60 nt, tract (AAAA/TTTT) vs no-tract median
max_curvature, bootstrap CI. Result: 0.346 vs 0.312, CI95
[-0.002, 0.074] includes 0. Mean_curvature exploratory: no split
(0.177 vs 0.174). Interpretation: short oligo constructs + crystal
packing wash out the gentle (~15°/tract) intrinsic bend that gel
assays see on long phased multimers. Applicability limit, not a
falsification of A-tract bending.

## Colocalization v2: PASS (10/12 = 83%, needed ≥75%)

Peak slice → nearest residue (`seq_0`/`seq_1` columns, added to
pipeline + `analyze --csv`) vs first 'TATA' in chain sequence,
|peak − (t+2)| ≤ 3 with prominence ≥ 1.8. Held-out: 1QN3/5/7/B/E
(both duplexes each) 10/10 colocated PASS with prominence 2.3–3.1;
1QN9 + 1I0J/M/Q skipped (no TATA in DNA — TATA-box mutants /
non-TATA constructs, named per protocol). Misses: 4ROD (Brf2-TBP
on tRNA promoter, out-of-class TATA-like site), 1DNK (not TBP at
all — DNase I complex, title-hit contamination; peak localized
exactly at its TATA d=0 but prominence 1.61 < 1.8, correctly
failed). Design anchor 1VOL (peak→residue 7 inside TATA 5–11)
reproduced across the QN family. The detector puts the kink at
the TATA box.

## Colocalization v2 (frozen 2026-11-16, BEFORE held-out runs)

Mapping: `seq_0`/`seq_1` CSV columns = nearest residue (auth_seq_id)
per strand per slice. Peak slice → 0-based order index of that
residue within its chain; TATA box = first 'TATA' substring in the
chain sequence (0-based t, box center t+2). PASS = either chain's
|peak_idx − (t+2)| ≤ 3 AND prominence ≥ 1.8. (Threshold 1.8, not 2.0:
design misses AIS 1.93/JFI 1.83 were marginal; location now carries
the specificity.) Design basis: 1VOL peak→residue 7 vs TATA 5–11.
Held-out: 4ROD, 1DNK, 1I0J, 1I0M, 1I0Q, 1QN3, 1QN5, 1QN7, 1QN9,
1QNB, 1QNE (QN-series need manual chain pairs like 1QN4).
Criterion: ≥6 analyzable, ≥75% PASS. No-TATA or chain-ambiguous
entries are skipped, named, not counted.
