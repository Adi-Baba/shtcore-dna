# Amendment A reproduction on the new core

Frozen protocol: sibling `docs/cohort-v3.md` Amendment A (193 groups,
318 structures). New core ran the full chain independently:
mmCIF parse → PCA axis → slices → descriptors → grouped
Spearman + 5,000 group-resample bootstrap (seed 20261116).

## Headline (new core, final binary)

- Group Spearman(omega, B) = **-0.1460**, 95% CI **[-0.2829, -0.0009]**
- Pearson = -0.1751; resolution-adjusted ≈ -0.04;
  resolution+GC-adjusted ≈ -0.03
- Verdict: **FALSIFIES** the positive proxy prediction.

## Old analysis (sibling, for comparison)

- Spearman = -0.1508, CI [-0.2448, -0.0526] (recomputed) /
  [-0.2876, -0.0063] (500-group run); adjusted -0.057 / -0.041.
- Same verdict. CIs overlap almost exactly.

## Parity evidence

- Per-structure mean omega: **bit-identical** to legacy
  `mean_omega_roughness` (318/318 matched, max abs dev 0.000000).
  Twist_centroid max dev 0.04; slices and tw0 exact.
- Per-structure mean B-factor: Pearson 0.9998 vs independent
  scratch parse (validates the new `b_factor` reader path).
- Same 318 structures, same 193 groups, zero skips beyond the
  ineligible manifest rows.
- Twist_moment and legacy writhe are INTENTIONAL divergences,
  documented in `full-parity.md`.

## Bugs the reproduction caught (all fixed in this core)

1. Jacobi eigensolver returned V rows instead of columns —
   silent wrong axis on any oblique cloud (caught via 2XE0:
   span 21 Å vs correct 76 Å). Regression test:
   `pca_finds_oblique_line_direction`.
2. Moment twist used per-strand central moments (no
   strand-separation signal) — added `combined_centroid` +
   `total_moments`.
3. Halve-then-unwrap destroyed winding — unwrap first, then halve.
4. Skewness used weighted mean; theory doc and legacy use the SUM.
5. Validity gate was `weight > 0`, keeping Gaussian-tail garbage
   slices (6A47: 100/100 vs correct 8/100) — now `> 1e-9` exactly
   like legacy.
6. Slice centers were edge-inclusive linspace; legacy uses bin
   midpoints — 3NYP dev 9.74 → 0.0000. Regression test:
   `centers_are_bin_midpoints`.
7. Totals used plain trapezoidal integration; legacy uses
   interior-window mean × full span — `interior_total`.
8. Tokenizer shredded `;`-quoted multiline text fields,
   misaligning entity loops (4Z8F chain C dropped) — line-oriented
   rewrite. Regression test: `semicolon_text_fields_do_not_...`.
9. Chain discovery had a ≥2-residue minimum and no entity check;
   legacy requires entity-polymer membership with no minimum.

Regenerate: `cargo run --bin batch -- --manifest
../sht-dna-rust/results/cohort-v2/structure_manifest.csv --out
/tmp/v3_newcore.csv --summaries
../sht-dna-rust/results/cohort-v1/structure_summaries.csv`
(obtained CI uses `--resamples 5000 --seed 20261116` defaults).
