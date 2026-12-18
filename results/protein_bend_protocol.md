# Protein-bend survey protocol (frozen 2026-11-16, BEFORE scoring)

## Question

Does the peak-curvature kink colocalize with the protein-DNA
contact footprint, across protein families?

## Contact footprint (from CIF, no external data)

- DNA atoms: phosphorus (P) of deoxyribonucleotide residues.
- Protein atoms: Cα of polypeptide entities (any chain).
- Contact: Cα within 12 Å of P. Footprint = contacted DNA
  residues (per label chain, auth_seq), expanded by ±2 residues
  along the chain for the colocalization test.
- Entries with zero contacts → excluded (named count).

## Kink

Per-slice `analyze --csv` profile; peak = max curvature slice;
prominence = max/median (descriptive). Peak → residues via
`seq_0`/`seq_1` → order index within chain (auth mapping).

## Colocalization rule

PASS = either chain's peak order-index lies inside the expanded
footprint of that chain.

## Scope / exclusions (fixed now)

- Only entries from archived `results/archive-legacy/bend_cohort.csv`
  (profiler already ran).
- Nucleosome/histone entries (title match 'nucleosome'/'histone')
  EXCLUDED from this survey — WRAP class, already validated;
  histone footprints cover the whole duplex (trivial pass).
- Drug/small-molecule-only complexes stay (no protein → excluded
  by zero-contact rule naturally).
- Chain-ambiguous (product chain selection fails) → skipped, named.

## Verdict

- Null rate per entry = (footprint_len + 4) / duplex_len,
  averaged over scored entries (peak uniform over slices).
- PASS = observed colocalization rate exceeds mean null rate by
  ≥ 15 percentage points, 5000-bootstrap 95% CI of the paired
  difference excludes 0.
- Family breakdown (TBP/TATA, CAP, DNase, polymerase, restriction,
  other — title keywords) descriptive only, no per-family gate.

## Failure

CI includes 0 or margin < 15 points → survey fails; report rate,
null, and family table. No post-hoc footprint/margin tuning.
