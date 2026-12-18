# Branch-aware sequence/SHT join audit

Run date: 2026-11-19. `sequence-sht` emits
`sequence-sht-slice-branches.csv` using branch-aware interpolation. It splits
residue-indexed energy steps at contour-direction changes and returns **all**
candidates spanning each SHT height. Mixed wrapped profiles are not collapsed
to `InsufficientCoverage`; nearest-height selection is not used. Each candidate
carries sequence-step ranges plus formatted `sht_source_start` and
`sht_source_end` slice/component/lineage provenance. No-candidate rows retain
the target height explicitly.

The run covered the existing ten-structure manifest at 32 slices and a 0.50 Å
raster. Seven protein/DNA complexes have at most one candidate per slice. The
three nucleosomes have 9–10 simultaneous branch candidates on most slices,
which is wrapped-contour ambiguity. Candidate rows are retained for aggregate
and component levels.

| entry | class | mapped slice rows / total | ambiguous rows | max branches | candidate rows |
|---|---|---:|---:|---:|---:|
| 1B94 | restriction-enzyme DNA | 106 / 128 | 0 | 1 | 106 |
| 1ZET | polymerase DNA | 98 / 128 | 0 | 1 | 98 |
| 4FLW | polymerase DNA | 100 / 128 | 0 | 1 | 100 |
| 4IX7 | BEN DNA | 106 / 128 | 0 | 1 | 106 |
| 2BAM | BamHI DNA | 110 / 128 | 0 | 1 | 110 |
| 1F0O | PvuII DNA | 110 / 128 | 0 | 1 | 110 |
| 2F5P | MutM DNA | 94 / 128 | 0 | 1 | 94 |
| 3O62 | nucleosome | 120 / 128 | 118 | 9 | 474 |
| 1KX4 | nucleosome | 122 / 128 | 120 | 10 | 482 |
| 1KX5 | nucleosome | 124 / 128 | 122 | 10 | 492 |

This is a mathematics/data-join result, not a biological result. The rows do
not prove that any branch is a plectoneme or that sequence energy causes an
apex. External 250-bp measured labels, matched fixed-sequence C4′ trajectories,
straight controls, and refinement/mirror/axis gates remain required before a
benchmark verdict.

Files:

- `sequence-sht-slice-branches.csv`: all branch candidates and explicit
  `NoCandidate` rows;
- `sequence-branch-summary.csv`: aggregate audit;
- `../sequence-sht-joined-steps.csv`: residue-indexed joined steps;
- `../sequence-sht-assignment-audit.csv`: residue/component/lineage provenance.
