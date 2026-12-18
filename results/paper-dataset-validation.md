# Paper tube-section dataset validation

Run date: 2026-11-18. Dataset: `PDB/dataset/hard_dataset/curated_nonredundant_duplex_metadata.json` (1,008 curated duplex records; structures under `PDB/dataset/hard_dataset/structures/`).

Command contract for sweep:

```text
target/release/analyze <structure>.cif --chains <author_chain_1>,<author_chain_2> --slices 32 --cell-size 0.50
```

Observed sweep:

| quantity | result |
|---|---:|
| records attempted | 1,008 |
| paper profiles completed (initial 0.50 Å sweep) | 902 |
| profiles completed after alias/cap fixes | 1,005 |
| explicit exclusions | 3 |
| completed profiles with finite `twist_turns` | 1,005 / 1,005 |
| twist minimum / maximum | -0.922807 / 1.341155 turns |
| mean twist | 0.030469 turns |
| mean lineage nodes | 143.819 |

Rejection causes: 103 author-chain pairs resolve to the same canonical
mmCIF label chain; two request chain IDs are absent from the first
model; one request chain ID is not a DNA chain in that model. These are
explicit reader errors, not silent row drops.

Paper-contract comparison:

- Successful rows produce actual raster tube sections, raw moments,
  component counts, and lineage nodes; no Gaussian section path is used.
- Finite twist and lineage output are stable enough for a first sweep,
  but arbitrary deposited structures have no single expected twist
  value. The observed range is therefore descriptive, not a paper
  prediction claim.
- The 1B94 convergence audit (48 slices, author chains C,D) failed at
  both 0.50→0.25 Å and 0.25→0.125 Å: the latter had zero `K` mismatches,
  but max relative area 0.0667, centroid drift 0.1618 Å, and normalized
  second-moment drift 2.8525 Å². Twist delta was only 2.81e-4 turns.
- Raw Theorem-5 mode also completed on 1B94: axis
  `[0.190424,-0.010417,0.981647]`, `twist_turns=-0.044912`, 94 lineage
  nodes at 32 slices.

Fine-grid convergence sample (first ten curated entries, 0.125→0.0625
Å, 12 slices) gave area drift ≤1.80%, centroid drift ≤0.0815 Å, Q/A
drift ≤4.354 Å², twist delta ≤6.47e-4 turns, and winding delta
≤6.46e-4 turns. One sample had a K mismatch. These observations set
provisional defaults: 0.125 Å cell size, numeric gates 2%, 0.10 Å,
5 Å², and 0.001 turns; identical component counts remain required.
They are empirical and must be revisited after broader convergence. With
these defaults, 9/10 sample structures pass; 4FLW is the sole sample
failure because one slice changes component count.

The PCA axis remains default. Raw-axis mode completed on 1B94 but the
sample does not support paying its search cost by default.

The empirical 0.125 Å default also required raising the finite raster
cap from 1,000,000 to 2,000,000 cells: 7PEV needed 1,203,796 cells.
Chain curation reduced 106 initial failures to 3 explicit exclusions. The
remaining records are RNA/DNA or missing-chain cases, documented in
`results/paper-dataset-chain-curation.md`; they are not coerced into a
DNA-only profile.
