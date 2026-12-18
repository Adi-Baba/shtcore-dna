# Residue-to-SHT assignment and external calibration

`sequence-sht` is the reproducible bridge between deposited DNA residues,
paper-faithful SHT tube sections, and the sequence nearest-neighbour model.
It takes an explicit structure manifest; it does not discover a residue/base
correspondence from geometry.

## Assignment contract

For each selected C4' residue, the binary records:

- `ResidueKey = (chain_id, residue_id, insertion_code)`;
- base parsed from the deposited component ID (`DA/DC/DG/DT` or `A/C/G/T`);
- projected height `h = x · axis`;
- nearest SHT slice and distance;
- nearest connected component, distance, and lineage node;
- separate aggregate/component assignment statuses.

The numeric height remains the residue's projected `h`. Slice/component IDs are
provenance, so multiple residues cannot be collapsed onto one slice height.
The existing `HelicalProfile::geometry_residues_from_assignments` adapter
checks all slice, component, and lineage indices before the projected height is
attached. Unknown or modified bases remain explicit and are never inferred
from C4' coordinates.

Run from `shtdna-core/`:

```text
cargo run --release --bin sequence-sht -- --slices 32 --cell-size 0.50
```

Outputs:

- `results/sequence-sht-assignment-audit.csv` — one row per residue;
- `results/sequence-sht-joined-steps.csv` — one row per sequence step and
  aggregate/component provenance level;
- `results/sequence-sht-slice-energy.csv` — interpolation onto actual SHT
  slice heights;
- `results/sequence-sht-slice-branches.csv` — branch-aware interpolation for
  wrapped/mixed profiles. Every candidate branch is retained with sequence-step
  and SHT slice/component/lineage provenance; `NoCandidate` rows are explicit
  and no nearest branch is chosen;
- `results/sequence-sht-summary.csv` — mapping, orientation, coverage, and
  conservation fields.

For the checked-in nucleosome panel, use the branch file rather than treating
the legacy single-valued slice file's `InsufficientCoverage` rows as evidence
that no sequence join exists. The branch audit is recorded in
`results/sequence-branch-audit/`.

## First real-structure run

The checked-in manifest contains ten local curated structures: seven
protein-bound duplexes and three nucleosome core particles. The run generated
1,046 residue audit rows (all canonical `A/C/G/T` in this panel), 2,052 mapped
step rows (aggregate and component levels), and 1,280 slice targets.

The assignment audit was complete for this panel: 1,046/1,046 aggregate rows
and 1,046/1,046 component rows had unique slice/component/lineage provenance.
The joined profiles had 1,026/1,026 mapped steps at each provenance level.
Six chains were increasing, four decreasing, and ten mixed in projected
sequence order. Mixed orientation is reported as a limitation: slice-energy
interpolation is withheld rather than forcing an axial order. Across both
levels, 263 slice targets were interpolated, 57 were outside the observed
residue-height range, and 320 were rejected for insufficient coverage.

These are mapping and numerical results, not evidence of sequence control of
SHT topology or biological function.

## External calibration

`results/external-dna-duplex-benchmark.csv` transcribes the two-state DNA/DNA
duplex rows from Table 2 of SantaLucia, Allawi, and Seneviratne (1996). The
paper reports `−ΔG°₃₇`; the runner stores the physical free energy as the
negative of that column and evaluates the model at 310.15 K and 1 M NaCl.
Non-two-state and terminal-AT rows are excluded from this first calibration
set. Source: <https://users.cs.duke.edu/~reif/courses/molcomplectures/DNA.Thermodynamics%26Kinetics/1996_SantaLucia_Jr.pdf>.

Calibration uses deterministic five-fold out-of-fold affine correction. The
raw model is evaluated separately from the calibrated model; no structure
geometry is used to fit sequence energetics. The current 40-sequence run gave:

| metric | raw model | out-of-fold affine correction |
|---|---:|---:|
| test bias (kcal/mol) | 0.04275 | 0.01056 |
| test MAE (kcal/mol) | 0.33950 | 0.36794 |
| test RMSE (kcal/mol) | 0.45488 | 0.49007 |

The raw model therefore remains the better held-out estimator in this small
benchmark; the affine correction is not promoted to a default. The reported
100% parameter-interval coverage is not experimental confidence coverage:
the current intervals represent model-parameter uncertainty only, while the
benchmark table supplies no per-sequence measurement uncertainty in this
artifact.

This is calibration of the sequence-energy layer on exact benchmark
sequences, not a claim that the ten deposited structures have measured binding
energies. The local structure panel has no matching experimental energy labels;
therefore no structure-level biological or binding conclusion is reported.

## Independent uncertainty-bearing cohort

`results/external-dna-duplex-benchmark-sugimoto1996.csv` is a disjoint cohort
of 49 sequences selected from Table 2 of Sugimoto et al. (1996). The source
study measured 50 DNA/DNA duplexes under 1 M NaCl conditions; its parameter
table reports an estimated `±0.1 kcal/mol` error for `ΔG°₃₇`. We carry that
reported common error into `measurement_sd_kcal_mol`; it is not a
replicate-specific standard deviation. Source: <https://archive.gfjc.fiu.edu/workshops/resources/literature/Amplification/Misc/Improved%20thermodynamic%20parameters%20and%20helix.pdf>.

The frozen evaluation assignment is `fold = row_index mod 5` in file order.
Each fold is held out once for a deterministic five-fold external test; the
affine correction is fit only on the other four folds. The run is:

```text
cargo run --release --bin sequence-sht -- \
  --benchmark results/external-dna-duplex-benchmark-sugimoto1996.csv \
  --output-dir results/sugimoto1996-calibration --slices 32 --cell-size 0.50
```

The resulting independent-cohort summary is:

| metric | raw model | out-of-fold affine correction |
|---|---:|---:|
| test bias (kcal/mol) | -0.06682 | -0.00702 |
| test MAE (kcal/mol) | 0.28985 | 0.30862 |
| test RMSE (kcal/mol) | 0.38237 | 0.38905 |

All 49 rows carry the source uncertainty. Raw 95% intervals formed by adding
parameter and measurement variance in quadrature cover 49/49 held-out rows
(100%); this is coverage for this finite benchmark, not proof of future
calibration. The affine correction again worsens MAE/RMSE, so no correction is
made a default. This remains sequence-layer calibration only: no structure,
binding, or biological-function claim is made.

The first uncertainty-bearing cohort is now complete. A remaining data gap is
a modern, replicate-level independent cohort; until that exists, the common
source error must not be presented as per-sequence experimental precision.

## Modern replicate-derived domain audit

The checked-in `results/external-dna-arraymelt-2025.csv` contains 26 external
Array Melt DNA hairpin constructs from the 2025 Ke et al. study. Each row uses
the published combined bootstrap `dG_37_se` (four replicate experiments are
combined in the source pipeline), rather than an invented common error. The
source describes bootstrap confidence/standard errors and public processed
data/code availability ([article](https://www.nature.com/articles/s41467-025-60455-4),
[analysis repository](https://github.com/GreenleafLab/nnn_paper)). The rows are
not duplex thermodynamic labels: they are hairpin energies at 37 °C and
0.063 M sodium. This distinction is deliberate and is retained in the
`hairpin_two_state` transition class.

The same frozen five-fold row-index split was run as a domain audit:

```text
cargo run --release --bin sequence-sht -- \
  --benchmark results/external-dna-arraymelt-2025.csv \
  --output-dir results/arraymelt2025-audit --slices 32 --cell-size 0.50
```

The duplex nearest-neighbour model is out of domain here: raw held-out MAE is
23.60580 kcal/mol and RMSE is 25.32452 kcal/mol, while an out-of-fold affine
domain correction gives MAE 0.35123 and RMSE 0.50277. The correction is not a
biological model and is not promoted; the result is a positive technical
discovery that the current duplex layer must not be applied to hairpin
energies without a secondary-structure model. The combined raw uncertainty
interval covers 0/26 rows, confirming that its duplex parameter uncertainty
does not transfer across structure classes.

For an additional independent duplex check, `results/external-dna-duplex-fish2007.csv`
contains ten directly measured DSC constructs from Fish et al. (2007)
([source paper](https://pdfs.semanticscholar.org/4013/895905adc7c5544fadbe9a68dbe9ba0ebcd0.pdf)), using
the Table-2 `σ²` values converted to per-row standard deviations and the
reported 298.15 K / 0.085 M Na⁺ conditions. The subset contains eight unique
perfect-match sequences plus the source's repeated construct and one
single-mismatch construct; it is therefore not a clean nearest-neighbour
training cohort. The frozen run is in `results/fish2007-audit/` and gives raw
MAE/RMSE `5.66312/7.30169` kcal/mol, affine out-of-fold MAE/RMSE
`3.43596/4.27150`, and raw combined interval coverage `4/10`. This is a
diagnostic of condition/mismatch/domain transfer, not a promoted correction.

The raw-replicate gate is implemented in `sht::replicate::aggregate_replicates`:
each sequence/condition needs at least two distinct replicate IDs, matching
temperature/salt, and finite energies. It emits the sample SD (`n−1`) and
rejects aggregate-only or mixed-condition rows. The gate is now populated by
the public Rangadurai et al. delta-melt data/scripts ([article](https://pmc.ncbi.nlm.nih.gov/articles/PMC9214542/),
[repository](https://github.com/alhashimilab/delta-melt-data)). The checked-in
builder `scripts/build_delta_melt_replicates.py` selects the unmodified
`scaf2_*_at_done` native-duplex controls, excludes the six source-documented
non-two-state contexts, and retains 32 distinct per-melt fitted-energy rows
from ten contexts (three to five replicates per context). These are
replicate-level fitted values from publicly released curves/scripts, not
synthetic expansion of a mean/SD table.

The source reports these native-duplex values at 37 °C; the cohort records
310.15 K and 100 mM NaCl for the A-T-opening panel. Figure 8A provides the
fixed scaffold diagram, so the builder reconstructs each full sequence as
`CGTG` + its three-base context + `ACGGC`; the original context is retained as
an audit column. This reconstruction is deliberately visible and should be
replaced by an explicit oligo table if a future release supplies one.

`src/bin/replicate-cohort.rs` routes the rows through the Rust validator and
writes `results/external-dna-duplex-delta-melt-benchmark.csv` plus
`results/delta-melt-calibration/replicate-audit.csv`. The subsequent
`sequence-sht` run is in `results/delta-melt-calibration/`:

| metric | raw model | out-of-fold affine correction |
|---|---:|---:|
| test bias (kcal/mol) | -0.10573 | -0.08003 |
| test MAE (kcal/mol) | 0.69622 | 0.93934 |
| test RMSE (kcal/mol) | 0.95835 | 1.08363 |
| raw combined interval coverage | 90% (9/10) | — |

The raw model remains the better held-out estimator for this small cohort;
the affine correction is not promoted. This is a useful positive data-quality
result (the raw replicate contract is satisfied) and a bounded calibration
check, not a claim that the ten structural SHT records carry sequence-energy
labels. The source's delta-melt paper also cautions that its thermodynamic
conformational preferences require calibration and that non-two-state curves
cannot be treated as reliable two-state energies; those rows remain excluded.

The 2024 ACS Omega optical-melt dataset remains a rejected aggregate-only
candidate: it reports repeated melts but releases fitted means and SDs, not
the per-melt ΔG rows. It is therefore not converted into synthetic
replicates ([paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC10785066/),
[supplement](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10785066/supplementaryFiles)).
