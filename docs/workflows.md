# Analysis workflows

[Back to the README](../README.md) · [Duplex analysis](#duplex-analysis) · [Bundled data](#bundled-data) · [External inputs](#external-inputs)

Run commands from the repository root. Examples write to `target/` to keep
the archived tables in [results](../results/) unchanged. Save any output
you want to retain before running `cargo clean`.

## Duplex analysis

Start with the [single-structure example](../README.md#analyze-a-duplex).
The [mmCIF reader](../src/io/mmcif.rs) resolves author and label chain IDs.
The [PDB reader](../src/io/pdb.rs) normalizes atom records before using the
same selection logic. Check that the reported chain pair matches the
intended duplex, especially when the file contains multiple models or chains.

### Settings for `analyze`

| Option | Default | How to use it |
| --- | --- | --- |
| `--chains A,B` | Automatic selection | Specify two DNA chains to resolve ambiguity. |
| `--axis` | `pca` | Use the principal axis as a baseline. Compare `raw-anisotropy` and `centered-anisotropy` as experimental alternatives. |
| `--slices` | 200 | Request heights along the axis. Check `valid_slices` in the summary. |
| `--tube-radius` | 1.0 Å | Sets the distance from a strand trace that defines the tube. Near contacts can merge as this increases. |
| `--cell-size` | 0.125 Å | Sets the transverse grid spacing. The raster allows up to 2,000,000 cells per section. |
| `--check-convergence` | Off | Use `2` to compare the selected spacing with half that spacing, holding the axis fixed. |

The [axis search](../src/sht/helical.rs) can maximize anisotropy using raw
moments about the frame origin or centered moments about each section's
centroid. Raw moments depend on translation. Both searches can favor cuts
along a helix. Compare with the [straight-DNA controls](../results/straight-control-panel/straight-control-panel.md)
before interpreting extra regions.

The [slice CSV](../src/sht/export.rs) includes raw second moments and both
phase conventions. `rho_twist` uses centered moments. `rho_twist_raw` keeps
the raw calculation for comparison. `axis_winding_proxy_turns` and
`sigma_axis_winding_proxy` depend on the chosen projection. See the
[writhe analysis](../results/writhe-orientation-audit.md) for the separate
curve-based calculations and their sensitivity to orientation and closure.

### Map sections back to the strands

`contour-apex` requires two chain IDs. The following example uses its
default sampling settings and selects candidate windows with at least
three components. Supply your own `duplex.cif` as in the README.

```bash
cargo run --release --locked --bin contour-apex -- duplex.cif \
  --chains A,B --axis pca --slices 32 --cell-size 0.50 --min-k 3 \
  --csv target/profile/sections.csv --apex-csv target/profile/apex.csv
```

A plane can cross one strand several times. The [assignment code](../src/sht/contour_slice_assignment.rs)
preserves all crossings. An empty apex table can be expected for straight
duplexes. For comparisons with position labels, use an explicit
[residue map](../scripts/build_contour_mapping.py) and retain every
[contour interval](../scripts/contour_score.py).

## Bundled data

These three examples use tables included in the repository.

### Nucleosome positioning

```bash
cargo run --release --locked --bin function-report -- \
  --cohort results/external-nucleosome-function-cohort.csv \
  --output target/reports/function.csv
```

The [report](../results/function-nucleosome-ablation.csv) compares sequence
features on a group holdout and a separate yeast map. The geometry and
protein-interface rows remain `not_evaluable` when their inputs are missing.
See the [cohort builder](../scripts/build_function_cohort.py) and
[feature definitions](protein-function-features.md).

### Replicate measurements

```bash
cargo run --release --locked --bin replicate-cohort -- \
  --raw results/external-dna-duplex-delta-melt-replicates.csv \
  --benchmark target/reports/duplex.csv \
  --audit target/reports/replicates.csv
```

This groups 32 fitted energy measurements into 10 native-duplex contexts
and records the sample standard deviations. The [calibration study](sequence-sht-calibration.md)
describes the exclusions and [held-out errors](../results/delta-melt-calibration/sequence-energy-calibration-summary.csv).
The [original extraction script](../scripts/build_delta_melt_replicates.py)
requires the separate delta-melt source directory via `--source-root`
and a destination CSV via `--output`.

### Sequence curvature

```bash
mkdir -p target/reports
cargo run --release --locked --bin curvature-baseline -- \
  --input results/external-plectoneme-constructs.csv \
  --output target/reports/curvature.csv --parameter-sd-fraction 0.05
```

The [curvature model](../src/sht/plectoneme.rs) uses sequence directly.
The 5% setting measures sensitivity to parameter changes. It supplies no
statistical confidence level. For complete tether constructs, the optional
`--apply-end-effects` switch uses `--binding-handle-bp` and
`--average-plectoneme-length-bp`. See the [model comparison](../results/external-plectoneme-model-port.md).

## External inputs

The original manuscripts and full coordinate collections live outside this
repository. The [source review](source-verification.md) records what could
be reproduced. The [replay guide](../results/source-verification/README.md)
lists source and coordinate hashes. Paths starting with `../PDB/` or
`../SHT_DNA/` in older reports refer to the original workspace.
The [legacy bend tables](../results/archive-legacy/) come from a retired
Gaussian smoothing workflow. The current CLI uses tube sections.

### Join sequence and geometry

Supply the mmCIF files listed in the [manifest](../results/sequence-sht-structures.tsv)
and replace `/path/to/structures` with their directory. Use the bundled
benchmark by default, or add `--benchmark target/reports/duplex.csv` after
running the replicate example.

```bash
cargo run --release --locked --bin sequence-sht -- \
  --manifest results/sequence-sht-structures.tsv \
  --structure-root /path/to/structures --output-dir target/sequence \
  --slices 32 --cell-size 0.50
```

The [sequence module](../src/sht/sequence.rs) reads base identity separately
from C4′ geometry. Check `sequence-sht-assignment-audit.csv` for ambiguous
or missing residue assignments before using the joined steps.
`sequence-sht-slice-branches.csv` preserves multiple candidate intervals
when a wrapped strand changes direction along the axis.
[Branch examples](../results/sequence-branch-audit/sequence-branch-audit.md)

### Review superhelical candidates

This run requires the curated chain metadata and the matching coordinate
directory. It reads the archived [sequence tables](../results/hard-apex-sequence/)
by default. Replace both input paths before running the script.

```bash
cargo build --release --locked --bin analyze
python3 scripts/hard_apex_cohort.py \
  --metadata /path/to/curated_nonredundant_duplex_metadata.json \
  --structures /path/to/structures --axis pca --slices 32 --cell-size 0.50 \
  --out target/apex/geometric.csv --bootstrap-out target/apex/bootstrap.csv
```

The [four candidates](../results/hard-superhelical-candidates.json) and
[archived comparison](../results/hard-superhelical-apex.md) illustrate why a
peak in component count alone leaves the location of an apex uncertain.

### Compare with measured plectoneme density

**Blocked by missing observations.** The [source audit](../results/external-plectoneme-source-audit.csv)
found no numeric density labels in the archived material. The
[trajectory audit](../results/external-trajectory-candidate-audit.md) also
found no verified C4′ trajectories for the comparison. The three templates
show the required columns for [labels](../results/external-plectoneme-labels.template.csv),
[SHT scores](../results/external-plectoneme-sht.template.csv) and
[quality checks](../results/external-plectoneme-gates.template.csv).
Run the command only after supplying populated files.

```bash
python3 scripts/plectoneme_benchmark.py \
  --input /path/to/labels.csv --baseline results/external-plectoneme-baseline.csv \
  --sht /path/to/sht.csv --gates /path/to/gates.csv \
  --output-dir target/plectoneme
```

The [benchmark specification](external-plectoneme-benchmark.md) defines
250-bp bins, control classes, construct-level holdouts and bootstrap
comparisons. The [trajectory manifest](../scripts/trajectory_manifest.py)
checks metadata. The [coordinate reader](../src/io/trajectory.rs) checks
C4′ atoms, strand order and base identity across models.

### Protein controls and decoys

- [Protein backbone controls](../results/protein-backbone-controls/protein-backbone-control-panel.md)
  compare section measurements with secondary-structure labels.
- [Protein interface features](../src/bin/protein-features.rs) require
  explicit DNA and protein selections. Interpretation depends on the
  [available labels](protein-function-features.md).
- The [decoy benchmark](../results/decoy-benchmark/decoy-benchmark.md) includes
  derived scores. Its [batch runner](../results/decoy-benchmark/run-decoys.sh)
  expects CASP14 targets in `data/casp14/targets/`, server models under
  `data/casp14/srv/` and TMalign at `data/decoys/3DRobot1.0/bin/TMalign`.
  Build both crates with `cargo build --release --workspace --locked`.
  Run the batch in a separate checkout because it writes into the archived
  benchmark directory.
