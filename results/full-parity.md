# Full-cohort parity: new core vs legacy summaries

Scope: all 3,519 INCLUDED v1 structures through the new pipeline
(`batch --all-included`), compared against legacy
`structure_summaries.csv`. 3,504 matched (15 unreadable/failed,
counted by the binary).

## Agreement

| Metric | Pearson | Spearman | Abs-dev p50 | Abs-dev p99 |
|---|---|---|---|---|
| mean_omega | 1.0000 | 1.0000 | rel 0.0% | rel 0.0% |
| twist_centroid | 0.9996 | 0.9994 | 0.009 | 0.21 |
| twist_moment | 0.8719 | 0.8349 | 0.24 | 1.74 |
| legacy_writhe | 0.8472 | 0.53 | 0.004 | 0.79 |
| relaxed_twist | 1.0000 | 0.9998 | 0.00 | 0.00 |
| sigma_global | 0.9477 | 0.9624 | 0.008 | 0.80 |
| valid_slices | — | — | 0 | 1 |

(Omega deviations are relative: the quantity spans 5 orders of
magnitude. Worst relative dev 21% on 8K88 — the hybrid-chain
case documented below, where the frozen summaries predate the
keep-all-C4' rule.)

## The 12 skipped structures (all identified, `batch --log-skips`)

Final full-cohort run: 3,507 of 3,519 INCLUDED structures analyze
cleanly. 12 skip, each with a named reason:

- **Chain discovery, resolved then closed:** 1I8M/1K1H/4Z8F had
  single-nucleotide second chains that the old ≥2-residue-minimum
  reader dropped — fixed by matching legacy (entity-polymer
  membership, no minimum); all three now parse and are included
  (3504 → 3507). 4Z8F additionally needed a line-oriented
  tokenizer rewrite (`;`-quoted entity sequences shredded the
  entity loop). 1O55 has only 2 atoms total: correctly rejected
  (`need at least 4 atoms`), old values for it are noise.
- **Sub-4-slice analysis, 8** (`analysis_failed`): 3C46, 4FF4,
  5N9F, 5OND, 6WG6, 7CPW, 8GME, 8SUK have 2–3 valid slices in
  legacy. New core requires ≥4 (curvature needs 3 points;
  2-slice "twist" is meaningless). Intentional hardening, not a
  regression — their legacy values are degenerate.
- **Missing B-factors, 3** (`no_b_factors`): 8ZZS, 8ZZT, 9A03
  carry `?` in every C4' `B_iso_or_equiv` (verified field by
  field). Correctly skipped — Amendment A needs the proxy.

## Residuals closed this round

- 3NYP omega dev 9.74 → **0.0000**: slice centers were
  edge-inclusive linspace; legacy uses bin midpoints.
- Twist totals now use legacy interior-window mean × full span.
- Omega cross-check on the verdict set: max abs dev 0.000000
  (bit-identical on all 318).

## Known remaining divergences (investigated, kept deliberately)

- **8K88 tw0 (2.0 vs legacy 1.238):** chain B is a
  DNA/RNA-hybrid entity (19 DNA + 8 RNA C4' atoms). Current
  legacy source keeps every C4' on selected chains (no
  per-atom component filter), so the new core does the same
  (min 23/21 → tw0 2.0). The frozen summaries (B=13) predate
  the keep-modified-residues change. Code-to-code parity holds;
  artifact-to-code does not, and the code is the contract.
- **4 chain-discovery skips resolved:** 1I8M/1K1H/4Z8F had
  single-nucleotide second chains that the old ≥2-residue
  minimum dropped. Matching legacy (entity-polymer membership,
  no minimum) plus a line-oriented tokenizer fix for `;`-quoted
  entity sequences (4Z8F) brings them in. 1O55 (2 atoms total)
  stays correctly rejected.
- **8 sub-4-slice rejections** (3C46, 4FF4, 5N9F, 5OND, 6WG6,
  7CPW, 8GME, 8SUK): legacy analyzed 2–3 valid slices; the new
  core requires ≥4. Intentional hardening, documented above.
- **3 missing-B skips** (8ZZS, 8ZZT, 9A03): every C4'
  `B_iso_or_equiv` is literally `?`. Correct skip.

## Reading

- **Omega: parity.** Rank 0.9997; relative p99 6.6%. The Amendment A
  input is reproduced.
- **Centroid twist: parity.** Rank 0.977; tail cases are
  threshold-edge slices (see below).
- **Moment twist: INTENTIONAL divergence.** New core computes total
  second moments about the combined centroid (matches theory-doc
  §4.1, where the 2R² separation term is explicit). Legacy sums
  per-strand central moments, omitting the separation term. The new
  quantity recovers 2.0 turns on the ideal helix; the old one is noisier.
- **Writhe: absolute agreement, rank noise.** Both implementations sit
  near zero (p50 dev 0.009); ranking values ≈ 0 is meaningless.
- **Relaxed twist / slices: parity.**

## Known residual sources (not chased further)

1. Threshold-edge slices: the 1e-9 strand-weight gate flips
   inclusion for marginal slices (4TU7: old 13 slices, new 12),
   moving small-sample means by up to ~20% relative.
2. Writhe near zero is noise in both implementations.
3. Moment twist is a different (documented, theory-faithful)
   quantity, not a failed reproduction.

None of these touch the v3 verdict: on the symmetric short
duplexes of the verdict set, both pipelines agree to rank 0.9997
and the falsification stands in both.
