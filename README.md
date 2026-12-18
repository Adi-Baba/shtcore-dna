# shtcore-dna

Dependency-free Rust implementation of the paper-faithful Shape–Height
Transform (SHT) tube-section model for DNA duplexes.

The paper tube path is now the only executable helical model. It represents
each ordered C4' strand as a radius-`r0` polyline tube, rasterizes transverse
plane intersections, preserves every connected component `K(h)`, and exports
raw area/first/second moments. The former Gaussian smoother, legacy axis
optimizer, batch driver, and proxy descriptor modules have been retired.

Theory sources: `../SHT_DNA/TxT/` (especially `HelixDNA_SHT`). Historical
parity and gap reports remain under `docs/` and `results/`; they describe
retired code where noted and are not executable entry points.

## Layout

- `src/geom/` — vector algebra, rigid alignment, PCA axis estimation, and
  transverse frames.
- `src/sht/tube.rs` — union-of-polyline-tubes rasterizer and raw section
  moments.
- `src/sht/helical.rs` — paper profile, PCA baseline, and raw Theorem-5
  anisotropy-axis search.
- `src/sht/contour_slice_assignment.rs` — ambiguity-preserving mapping from
  every tube section/component back to all ordered residue-segment crossings
  and max-`K` contour apex windows.
- `src/sht/lineage.rs` — explicit component birth/death/split/merge graph.
- `src/sht/export.rs` — aggregate slice, component, and lineage CSV tables.
- `src/sht/convergence.rs` — two-resolution convergence gate.
- `src/sht/twist.rs` and `src/sht/sigma.rs` — paper twist and global sigma
  calculations.
- `src/sht/sequence.rs` — validated base/base-pair-step features and
  configurable nearest-neighbour thermodynamic estimates with propagated
  parameter intervals; keyed residue-to-SHT-height joins with explicit
  missing/ambiguous states and slice/component provenance; independent of base
  identity in C4' geometry. `HelicalProfile::geometry_residues_from_assignments`
  validates caller-supplied residue-to-section mappings.
- `src/sht/writhe.rs` — independent polygonal edge-vector and Simpson
  differential writhe estimators for the wrapped-DNA research gate.
- `src/sht/plectoneme.rs` — published dinucleotide intrinsic-curvature
  sequence baseline; never infers sequence from C4' geometry.
- `src/io/mmcif.rs` — deterministic first-model mmCIF C4' duplex reader with
  explicit author/label chain resolution.
- `src/io/pdb.rs` — legacy PDB normalization into the same `_atom_site` loop;
  `ATOM` records only, model labels and altlocs preserved, malformed coordinates
  rejected before geometry. `read_structure` dispatches mmCIF vs PDB.
- `src/io/trajectory.rs` — fail-closed multi-model C4' adapter; mmCIF and PDB
  ensembles are normalized before selection. Phosphate or
  coarse-grained bead coordinates are rejected rather than relabeled, and
  chain/order/base identity must remain fixed across models; accepted models
  expose canonical strand sequences for metadata joins.
- `src/io/protein.rs` — explicit first-model protein atom reader with chain/
  entity selection and deterministic alternate-location handling.
- `src/bin/analyze.rs` — single-structure SHT CLI.
- `src/bin/contour-apex.rs` — contour-aware section/apex CSV export; it never
  collapses a looped projection to one nearest residue.
- `src/bin/sequence-sht.rs` — explicit residue-to-slice/component assignment
  audit, joined sequence-energy run, and external calibration report.
- `src/bin/protein-features.rs` — explicit DNA/protein selection and CSV
  interface-feature export.
- `src/bin/function-report.rs` — label-gated, sequence-only nucleosome
  positioning ablations with a group holdout and independent yeast replication;
  SHT/protein blocks fail closed when coordinates/labels are absent.
- `src/bin/replicate-cohort.rs` — fail-closed raw-replicate aggregation into
  the benchmark contract used by `sequence-sht`.
- `src/bin/curvature-baseline.rs` — scores construct sequences with the
  published dinucleotide curvature table and exports per-position profiles.
  The Rust implementation ports the public Igor transform, tangent-angle,
  compliance, and eight-direction Boltzmann equations; end effects are
  opt-in for complete tether constructs.
- `scripts/build_function_cohort.py` — reproducible small-cohort builder from
  the cited Sahrhage supplementary sequences and Nucleosome Explorer map.
- `scripts/build_delta_melt_replicates.py` — reproducible extraction of
  native-duplex per-melt rows from the public delta-melt repository.
- `scripts/hard_apex_cohort.py` — runs the paper-tube engine over the curated
  hard-DNA cohort, applies the monotone residue-to-axis gate, defines an
  explicit multipass apex candidate, and bootstraps sequence-energy alignment.
- `src/sht/protein.rs` and `src/sht/function.rs` — label-gated interface
  descriptors and group-disjoint function-evaluation scaffolding; neither
  infers binding or biological function without external labels.
- `src/sht/replicate.rs` — fail-closed aggregation of raw replicate energy
  rows into sample-SD cohorts; aggregate-only rows are rejected.
- `scripts/plectoneme_benchmark.py` — validates the published 250-bp
  plectoneme-density table and computes held-out/bootstrap SHT-vs-curvature
  metrics when raw labels and construct-level refinement/mirror/axis gates are
  supplied.
- `scripts/contour_score.py` — maps every contour interval through an explicit
  residue/base-position table into benchmark score bins; no nearest-residue
  collapse.
- `scripts/trajectory_manifest.py` — fail-closed metadata gate for supplied
  fixed-sequence/linking-condition/force C4' trajectories; coordinate content
  is still validated by `shtdna::io::trajectory`.
- `scripts/build_contour_mapping.py` — converts a residue-assignment audit to
  the explicit contour mapping contract; its residue-index fallback is only a
  local structural smoke-test coordinate.

## CLI

```text
analyze <file.cif|file.pdb> [--axis pca|raw-anisotropy] [--slices N]
        [--tube-radius A] [--cell-size A] [--check-convergence FACTOR]
        [--csv slices.csv] [--components-csv components.csv]
        [--lineage-nodes-csv nodes.csv] [--lineage-edges-csv edges.csv]
        [--lineage-events-csv events.csv] [--chains A,B]

contour-apex <file.cif|file.pdb> --chains A,B [--axis pca|raw-anisotropy]
        [--slices N] [--cell-size A] [--min-k N]
        [--csv sections.csv] [--apex-csv apex.csv]

curvature-baseline --input constructs.csv [--output profile.csv]
        [--parameter-sd-fraction f] [--apply-end-effects
        --binding-handle-bp n --average-plectoneme-length-bp n]
```

The checked-in external profiles use `--parameter-sd-fraction 0.05`; this is
an explicitly labeled parameter-sensitivity envelope, not a statistical CI.

`--axis raw-anisotropy` evaluates the paper's raw Theorem-5 energy on the
actual rasterized sections. `--axis pca` is the empirical default. Scientific
runs should include `--check-convergence 2`; the default raster is 0.125 Å
with a finite 2,000,000-cell allocation guard.

The sequence/SHT bridge runs with:

```text
cargo run --release --bin sequence-sht -- --slices 32 --cell-size 0.50
```

Its manifest, benchmark, audit contract, and current held-out results are
documented in `docs/sequence-sht-calibration.md`.
Wrapped structures additionally emit
`results/sequence-sht-slice-branches.csv`, preserving all monotone contour
energy candidates instead of collapsing mixed axial orientation to one value.

The supervised-function gate can be exercised with the checked-in labeled
cohort and report:

```text
cargo run --release --bin function-report -- \
  --cohort results/external-nucleosome-function-cohort.csv \
  --output results/function-nucleosome-ablation.csv
```

The report is a sequence-only diagnostic. It includes experimentally labeled
nucleosomal/linker rows, a group-disjoint holdout, and an independent
S. cerevisiae map replication. Missing C4' geometry and protein-interface
labels are reported as `not_evaluable`; no function claim is inferred.

The modern duplex replicate gate is run with:

```text
python3 scripts/build_delta_melt_replicates.py \
  --source-root /path/to/delta-melt-data \
  --output results/external-dna-duplex-delta-melt-replicates.csv
cargo run --release --bin replicate-cohort -- \
  --raw results/external-dna-duplex-delta-melt-replicates.csv \
  --benchmark results/external-dna-duplex-delta-melt-benchmark.csv \
  --audit results/delta-melt-calibration/replicate-audit.csv
cargo run --release --bin sequence-sht -- \
  --benchmark results/external-dna-duplex-delta-melt-benchmark.csv \
  --output-dir results/delta-melt-calibration --slices 32 --cell-size 0.50
```

This uses 32 distinct per-melt fitted-energy rows (10 native-duplex
trinucleotide contexts, three to five replicates each) from the public
Rangadurai et al. data/scripts, excluding the repository's six non-two-state
contexts. The full 12-mer `scaf2` sequence is reconstructed explicitly from
Figure 8A (`CGTG` + context + `ACGGC`); the context remains in the raw CSV as
an audit field. The held-out run gives raw MAE/RMSE 0.69622/0.95835 kcal/mol
and 90% combined parameter-plus-replicate interval coverage (10 rows). This
small motif panel is a calibration check, not a new default and not evidence
that SHT geometry contains sequence identity.

The hard-dataset superhelical-apex audit is run with:

```text
python3 scripts/hard_apex_cohort.py --axis pca --slices 32 --cell-size 0.50
```

The four explicitly deposited supercoiling candidates are listed in
`results/hard-superhelical-candidates.json`. Their PCA/raw-axis and refined
grid outputs, assignment gate, and inconclusive verdict are documented in
`results/hard-superhelical-apex.md`.

The external sequence/supercoiling benchmark contract is documented in
`docs/external-plectoneme-benchmark.md`. Run its fail-closed importer with:

```text
python3 scripts/plectoneme_benchmark.py \
  --input results/external-plectoneme-labels.csv \
  --baseline results/external-plectoneme-baseline.csv \
  --sht results/external-plectoneme-sht.csv \
  --gates results/external-plectoneme-gates.csv \
  --output-dir results/external-plectoneme-benchmark
```

The checked-in run is `blocked_raw_labels_unavailable`: the source paper
reports that raw density values are available from the corresponding authors,
but numeric labels are not present in this checkout. No experimental value is
fabricated; the public-source audit is recorded in
`results/external-plectoneme-source-audit.csv`. Once supplied, the script preserves 250-bp bins and controls,
holds out complete construct sequences, and only calls incremental SHT value
when every matched construct passes refinement, mirror, and axis-stability
gates and the bootstrap CI for `SHT − intrinsic-curvature` excludes zero.
Caption-level construct classes and replicate counts are preserved separately
in `results/external-plectoneme-construct-metadata.csv`; they do not replace
the missing per-bin density labels.
Header-only label, SHT-score, and gate templates are provided under
`results/external-plectoneme-*.template.csv` for a direct data handoff.
Gate rows may additionally provide `convention_sign_ok`; an explicit false
value produces `falsified_geometric_convention`.
They may also provide `straight_control_ok` plus raw-control `K`/multipass and
refinement diagnostics; an explicit false value produces
`tube_model_limitation_gate_failure`.
Any SHT comparison additionally requires `trajectory_adapter_ok=true` and a
non-empty `trajectory_source` for every construct; otherwise the evaluator
returns `inconclusive_missing_trajectory_adapter`.
The separate trajectory-source audit is
`results/external-trajectory-source-audit.csv`; reported oxDNA conditions were
found, but no validated C4′ coordinates. Three public York all-atom candidates
are now recorded: a 2.09-GB plectoneme archive, an AMBER linear-supercoil
archive, and a 480-MB IHF minicircle archive. Their coordinate contents remain
blocked or unverified, so none is yet admitted to SHT
(`results/external-trajectory-candidate-audit.md`).

## Validation

- `tests/paper_ground_truth.rs` covers ideal helix, superhelix/plectoneme,
  merge/split lineage, and wrapped geometry.
- `results/paper-dataset-validation.md` records the 1,008-entry structural
  sweep and convergence observations.
- `results/paper-dataset-chain-curation.md` records the 106 rejected mapping
  audit and the three intentional non-DNA exclusions.
- `results/archive-legacy/` contains raw bend-cohort outputs from the retired
  Gaussian/batch workflow, retained only for provenance.
- `results/discoverymode-control/1BNA-contour-control.md` records a deposited
  straight-DNA control: PCA remains `K=2`, while raw-axis output shows a
  resolution-sensitive `K=3` artifact. This does not change defaults.
- `results/straight-control-panel/straight-control-panel.md` expands that
  audit to 102D and 111D: the PCA control remains two-threaded, while raw-axis
  multipass/apex artifacts recur across all three duplexes.

## Test

The test suites run from a clean checkout. Replaying the structural studies
requires the external coordinate collections referenced in their reports.
The [decoy benchmark](results/decoy-benchmark/decoy-benchmark.md) includes
the scores and runner. To rerun it, place CASP14 inputs in
`data/casp14/targets/` and `data/casp14/srv/` and supply TMalign at
`data/decoys/3DRobot1.0/bin/TMalign`.

```text
cargo test --workspace --all-targets --locked
python3 -m pytest -q scripts
cargo clippy --all-targets -- -D warnings
cargo fmt --check
```
