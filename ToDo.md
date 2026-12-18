# shtdna-core research and implementation TODO

## Research aim

Use the Shape–Height Transform (SHT) to discover reproducible geometric
properties of DNA and its helical strands, with a focus on how human DNA
wraps around histones and interacts with proteins. Test what SHT reveals
beyond established measures of DNA shape, then investigate whether those
patterns relate to biological function in cells.

**First question.** For the same DNA sequence wrapped around human histones,
does CpG methylation produce a local change in strand geometry that SHT can
detect consistently across independent structures?

## Current priorities · 17 December 2026

The [source verification](docs/source-verification.md) documents the
limits of aggregate reconstruction, strand pairing and sampling. Keep the
frozen studies below as historical results. Record new analyses separately.

### 1. Make the geometry reliable

- [ ] **First fix the mmCIF reader.** Preserve C4′ coordinates of modified
  DNA residues such as `5CM` recorded as `HETATM` on selected polymer chains.
  Exclude unrelated ligands. Add a regression test for 5B2I and 5B2J that
  recovers 146 positions per strand in both structures and retains the four
  methylated cytosines per strand in 5B2J. The current reader returns 142.
- [ ] Validate strand direction and residue pairing against independent
  annotations. Record gaps, overhangs, alternate conformers and ambiguous
  matches. Use the [488-entry control](results/source-verification/sensitivity.json)
  to check direction and investigate the five disagreements.
- [ ] Test translations, rotations, axis choice, tube radius, height sampling
  and raster spacing independently. Flag unreliable phase near circular
  sections and at endpoints. Include 1BNA and the ten-turn helix as tests.

### 2. Measure candidate properties

- [ ] Compute local anisotropy `η = (λ₁ − λ₂)/(λ₁ + λ₂)` from the ordered
  eigenvalues of the centered section moment matrix. Test its local rate
  of change `|dη/dh|` against sampling noise and retain valid coverage.
- [ ] Measure strand area asymmetry `|A₁ − A₂|/(A₁ + A₂)` only where each
  component maps uniquely to one of the two strands. Mark zero denominators
  and unresolved assignments as missing. For wrapped DNA, use local sections
  and contour positions to distinguish separate passes through one plane.
- [ ] Check prior literature and existing shape descriptors for each
  candidate. Document what it measures, its units, invariances and failure
  cases before claiming novelty.

### 3. Test the methylation hypothesis

- [ ] Pilot the comparison on unmethylated 5B2I and methylated 5B2J. Align
  corresponding residues and compare changes near CpG sites with matched
  regions away from them. Quantify sensitivity to coordinate uncertainty,
  structural resolution and section settings. Treat this pair as exploratory.
- [ ] Before testing independent pairs, specify the primary measurement,
  comparison windows, minimum meaningful effect, null model and uncertainty
  analysis. Keep related sequences and structures together across splits.
  Count independent structures or pairs as replicates, never individual slices.
- [ ] Compare curvature, twist and groove width alone with the same baseline
  plus SHT features. Report held-out improvement, uncertainty, exclusions
  and null results. Check whether the pattern replicates in human DNA.

### 4. Connect structure to biology

- [ ] Extend validated measurements to nucleosome wrapping, local bending,
  protein contacts, sequence variation and supercoiling. Use independent
  measurements for each question, including actual contact annotations
  for binding and physical reference data for torsional states.
- [ ] Distinguish a new mathematical descriptor, a replicated structural
  pattern and a biological effect. Require independent evidence from human
  cells before drawing conclusions about DNA behavior in the body.

## Implementation history and existing studies

The original migration replaced the Gaussian C4′ profile with the
tube-section model described in `SHT_DNA/TxT/`. Mark implementation tasks
complete only after code, focused tests and the full Rust gate pass.

## Completed foundation

- [x] Model each ordered C4' strand as a radius-`r0` polyline tube.
- [x] Rasterize transverse tube sections and preserve all components
  `K(h)` with raw `A`, `M`, and `Q` moments.
- [x] Compute paper-model helical phase and twist from raw aggregate
  moments, without silently using the Gaussian smoother.
- [x] Record cross-height component births, deaths, splits, merges,
  isolation, and ambiguity in a lineage graph.
- [x] Add two-resolution raster convergence reporting and a CLI gate.

## Current implementation work

- [x] Implement the paper's raw Theorem-5 anisotropy-energy axis
  search using actual tube sections, not the legacy Gaussian optimizer.
- [x] Export component-level and lineage-level CSVs, not only aggregate
  slice values.
- [x] Add analytic ground-truth fixtures: ideal helix,
  superhelix/plectoneme, component merge/split, and wrapped geometry.
- [x] Run the resulting engine on the intended structural dataset and
  compare outputs against the paper's predictions.
- [x] Tighten/default axis and acceptance thresholds only after those
  observed convergence and data results exist.

## Legacy removal gate

- [x] Retire `sht::pipeline`, Gaussian slicing, legacy proxy output, and
  batch-only callers after paper component/lineage CSV coverage and the
  documented migration result.
- [x] Delete unreachable legacy code and tests after the caller audit
  confirmed no public or binary caller remained.
- [x] Remove legacy-generated raw outputs from the active results surface;
  preserve them only under `shtdna-core/results/archive-legacy/`.

Legacy executable modules are removed. Historical parity and theory-gap
reports remain as archival evidence and are explicitly non-executable.

## Next research gate: real wrapped DNA

- [x] Run 4–10 real nucleosome structures plus straight-DNA controls through
  paper tube sections at two resolutions.
- [x] Measure interior `K(h)` multipass fraction, component births/deaths,
  merges/splits, and axis stability.
- [x] Add a clean paper-faithful differential writhe estimator,
  `ΔWr = Wr(wrapped strand) − Wr(matched straight control)`; do not restore
  the retired legacy proxy.
- [x] Cross-check differential writhe with edge-vector and Simpson
  integration, mirror symmetry, and refinement convergence.
- [x] Predeclare and apply the verdict: negative converged `ΔWr` with CI
  supports real superhelical writhe; mixed/unstable components indicate a
  tube-model limitation; wrong sign falsifies the geometric convention. The
  expanded ten-structure run remains converged positive, so the frozen
  outcome is wrong-sign falsification pending orientation audit.

## Next research gate: writhe convention and SHT shape validation

The positive multipass result is retained.  The converged positive `ΔWr` is
not accepted as biological support until the orientation convention is fixed.
No axis or acceptance default may change during this gate.

- [x] Add signed analytic fixtures for right- and left-handed helices,
  superhelices/plectonemes, and mirrored chains. Edge-vector and Simpson
  estimates agree, mirrors reverse sign, and consistent chain reversal
  preserves `ΔWr` (`results/writhe-orientation-audit.md`).
- [x] Record deposited-chain ordering, partner reversal, and both-strand
  writhe signs in `results/wrapped-nucleosome-orientation.csv`; compare them
  with independently constructed duplex-centerline writhe.
- [x] Orient matched straight controls along deposited residue progression;
  this removed an arbitrary PCA-axis sign that produced spurious ~9-turn
  deltas in three expanded structures.
- [x] Separate local duplex handedness from superhelix handedness in the
  analytic geometry. The paper-faithful wrap now uses positive local twist
  and negative superhelix pitch; its strand and reconstructed-centreline
  writhe signs are exported separately.
- [x] **Resolve the deposited-coordinate versus paper handedness component.**
  The orientation export shows positive local phase slope for all ten entries
  (`0.021734…0.057505` turns/residue) and negative centreline pitch for 9/10;
  3AN2 is effectively zero. This matches the paper's positive-twist/
  negative-pitch convention and rules out a global coordinate reflection
  (`wrapped-nucleosome-orientation.csv`).
- [x] Build a bending-independent matched control from a parallel-transported
  local-twist phase. Local slopes are `0.0841…0.0924` turns/residue; the open
  differential remains positive (mean `+1.326217`, CI `[1.123543,1.499466]`),
  while centreline closure is unstable. This rules out a PCA-frame phase error
  without promoting the open estimator
  (`wrapped-nucleosome-transported-control.csv`).
- [x] Export the paper’s tube-profile projected axis-winding differential
  separately from Gauss writhe. It is negative for all ten structures, mean
  `−0.074718`, CI `[−0.139551,−0.037440]`, supporting the paper’s left-handed
  superhelical-winding observable while leaving full open-curve writhe
  closure-gated (`wrapped-nucleosome-paper-sht-winding.csv`).
- [x] Resolve the remaining matched-control/entry-exit closure estimand as an
  explicit non-identifiability result. The 7XX6 phase sweep and ten-core
  transported-control audit show control sensitivity, while no core-only
  entry/exit map is physically specified; no hand-flip or default change is
  allowed (`results/closure-identifiability.md`).
- [x] Quantify open-curve closure sensitivity for nucleosome strands and
  centerlines with an explicit closed-polygon diagnostic
  (`results/wrapped-nucleosome-closure-sensitivity.csv`). The direct
  endpoint-to-endpoint closure is strongly closure-dominated (closed
  differential values 9.1–27.0 turns versus open 0.43–0.77 turns), so it is
  not promoted to the primary estimator; the physical `ΔWr` sign still
  requires an explicit tangent/entry-exit closure convention.
- [x] Add tangent-extension closure sensitivity at 1×/2×/4× reference
  scales. All ten structures are negative at every scale (mean −0.163,
  −0.239, −0.287 turns), providing a robust sign diagnostic without changing
  the primary open-curve estimator.
- [x] Test the same tangent extension on reconstructed duplex centrelines;
  reject it as a physical closure because 1×/2×/4× values span roughly
  `−11.4…+8.7` turns with no stable sign or scale.
- [x] Implement a separate geodesic tangent-indicatrix diagnostic with an
  explicit reference direction and mirror test. Its branch/local-helical
  offset is recorded, not interpreted as biological writhe.
- [x] Export explicit indicatrix branch candidates (`k = −2…+2`) rather than
  selecting a branch silently (`results/wrapped-nucleosome-indicatrix-branches.csv`).
  The `k=+2` candidates are negative for all ten entries and close to the
  tangent-extension diagnostic, but remain unpromoted pending an independent
  homotopy/closure justification.
- [x] Resolve the indicatrix branch by a declared linear homotopy from each
  matched straight control (`results/wrapped-nucleosome-indicatrix-homotopy.csv`).
  All ten paths select `k=+2` continuously, with final values
  `−0.460…−0.036` turns. The branch and final values are identical at
  20/40/80 steps; the 40-step maximum jump is `0.462` turns.
- [x] Add structure-level uncertainty for the three writhe conventions:
  open edge mean `0.6085` (95% CI `[0.5536,0.6608]`), tangent-extension
  mean `−0.2394` (`[−0.2800,−0.2009]`), and homotopy-indicatrix mean
  `−0.3417` (`[−0.3975,−0.2659]`) in
  `results/wrapped-nucleosome-writhe-convention-summary.csv`.
- [x] Validate branch homotopy on the analytic wrapped-superhelix fixture:
  20/40/80-step stability and exact mirror sign reversal are covered by
  `analytic_wrap_homotopy_resolves_indicatrix_branch_stably`.
- [x] Confirm the analytic homotopy estimator grows in magnitude from a
  0.75-turn to a 1.5-turn superhelix (`analytic_homotopy_writhe_grows_with_superhelical_turns`).
- [x] Stress-test real-panel branch selection with linear, quadratic, and
  smooth-step schedules (`results/wrapped-nucleosome-indicatrix-path-sensitivity.csv`).
  All ten structures have identical final values and `k=+2` under all three
  schedules.
- [x] Select the paper-faithful observable without inventing an open Gauss
  closure: TxT's tube-profile projected axis winding is promoted as the
  paper-level observable, while no physical tangent/entry-exit closure is
  promoted. All candidate closures and their CIs are retained as no-go
  diagnostics (`results/closure-identifiability.md`).
- [x] Add a linker-containing nucleosome closure panel (7XX6, 169-mer DNA
  chains). Its strand and centreline closures disagree strongly, so it is
  retained as a separate endpoint-regime control rather than pooled into the
  ten-core statistics (`results/linker-closure-audit.md`).
- [x] Trim 8–14 deposited residues from each end of 7XX6 to audit its inferred
  147-bp core. Open strand `ΔWr` remains negative across all windows, but
  centreline and tail-scaled tangent values remain unstable; record this as an
  endpoint/control sensitivity, not biological support (`linker-core-window-audit.csv`).
- [x] Verify the 7XX6 core anomaly independently: both strands retain the
  negative sign, exact mirror reverses it, and reversing both chains preserves
  it. The observed-phase control then flips every window positive, proving the
  negative result is control-estimand sensitivity rather than a
  convention-independent writhe discovery (`linker-core-control-sensitivity.csv`).
- [x] Sweep the control slope continuously from nominal to observed phase.
  Every 7XX6 trim window crosses smoothly near interpolation 0.5, proving the
  sign change is a control-model transition rather than a numerical branch
  jump (`linker-core-phase-sweep.csv`).
- [x] Bootstrap the seven phase-crossing fractions: mean `0.4883`, 95% CI
  `[0.4801,0.4947]`. The transition is stable across core windows but does not
  select a physical control phase (`linker-core-phase-uncertainty.csv`).
- [x] Run the same nominal→observed control-coordinate morph on all ten core
  structures. Every entry stays positive with no crossing, showing that the
  7XX6 transition is endpoint/structure-specific (`wrapped-nucleosome-control-morph.csv`).
- [x] Cross-check the ten-core morph midpoint with Simpson integration. All
  ten edge/Simpson deltas agree to exported precision (`control-morph-midpoint.csv`).
- [x] Add centerline-level homotopy uncertainty. The ten-structure mean is
  `−0.000750` with CI `[−0.063510,0.049814]`; all block CIs cross zero, so the
  predeclared verdict is tube/closure limitation rather than writhe support
  (`wrapped-nucleosome-centerline-homotopy.csv`).
- [x] Add an endpoint-conditioned geodesic tangent-loop closure diagnostic.
  Its centreline mean is `−0.075118` with CI `[−0.632811,0.344868]`, identical
  at 4/8/16/32 subdivisions; strand values remain branch/control dominated,
  so the method is rejected for physical promotion
  (`wrapped-nucleosome-geodesic-closure-refinement.csv`).
- [x] Audit the same closure on structure-preserving overlapping 50%-chain
  windows without rescaling. The mean is `−0.175244` with CI
  `[−0.515914,0.151418]`; most per-entry intervals cross zero, confirming that
  the broad homotopy uncertainty is not an independence artifact
  (`wrapped-nucleosome-geodesic-window.csv`).
- [x] Implement a topology-preserving homotopy residue-edge bootstrap. The
  full-structure branch is selected once, local spherical-area terms are
  rescaled and bootstrapped without reselecting branches, and homotopy CIs
  are exported with the panel uncertainty table.
- [x] Add a 50%-chain overlapping-block uncertainty diagnostic that preserves
  the full-chain branch and distributed endpoint closure while accounting for
  adjacent-edge correlation. Its intervals narrow but still cross zero, so it
  does not promote homotopy writhe or alter defaults.
- [x] Record the closure promotion matrix and explicit no-go decisions for
  endpoint, tangent-centreline, residue-bootstrap, and linker regimes
  (`shtdna-core/results/closure-decision-matrix.md`).
- [x] Audit endpoint-displacement versus residue-oriented axis references for
  the indicatrix homotopy. Continuous wrapped-strand values agree across all
  ten entries; branch labels are treated as a reference-dependent gauge
  (`wrapped-nucleosome-reference-sensitivity.csv`).
- [x] Test a smooth cubic Hermite entry/exit bridge at 0.5×/1×/2× endpoint
  chord handles. Its strand scale dependence and unstable centreline sign
  reject it as the production closure (`wrapped-nucleosome-hermite-closure.csv`).
- [x] Test the four-point planar axis closure used for linker-containing
  chromatin trajectories at 1×/3×/10× axial margins. It is closure-dominated
  on isolated core DNA and requires actual linker geometry, so it is rejected
  for the primary panel (`wrapped-nucleosome-planar-closure.csv`).
- [x] Resolve the broad, zero-crossing residue-edge homotopy CIs with a
  structure-preserving closure/window audit. Geodesic full-chain and 50%
  windows remain zero-crossing, so the correct resolution is non-identifiability:
  homotopy writhe is not promoted and production defaults are unchanged
  (`results/closure-identifiability.md`).
- [x] Rerun the existing five-structure nucleosome panel after the audit and
  expand to ten diverse nucleosomes plus matched straight-DNA controls at both
  raster resolutions (`results/wrapped-nucleosome-validation.csv`). The
  expanded run remains sign-gated; no physical handedness flip is applied.
- [x] Add a deterministic reusable bootstrap-interval module with fixed seed,
  percentile CI, mean/median/max, fraction, and validation tests.
- [x] Integrate uncertainty estimates into the structural runner: bootstrap
  residue and slice windows for `ΔWr`, interior multipass fraction, mean/max
  `K(h)`, lineage-event rates, and axis stability; write
  `results/wrapped-nucleosome-uncertainty.csv`.
- [x] Audit nominal versus observed-phase straight controls; retain nominal
  B-DNA phase because observed projected phase absorbs superhelical axis
  rotation (`results/wrapped-nucleosome-control-sensitivity.csv`).
- [x] Validate SHT against known geometric DNA classes: ideal B-DNA
  (`K≈2`, correct phase/twist), wrapped nucleosome-like coils (multipass `K`,
  branches, signed closure diagnostics), plectonemes/superhelices (writhe and
  merges/splits), kinked/protein-bent DNA (bend versus multipass separation),
  and mirrored structures (exact sign reversal). Evidence is in the analytic
  integration suite and `results/geometric-shape-observables.csv`; biological
  interpretation remains closure-gated.
- [x] After the sign audit, reruns, and uncertainty checks, record the
  evidence-backed axis and acceptance defaults. PCA, 0.125 Å cells, 2% area,
  0.10 Å centroid, 5 Å² normalized moment, 0.001-turn twist/winding gates,
  and strict component identity remain frozen because observed convergence
  does not justify tightening them (`results/default-freeze.md`).

## Exploratory geometry track: mathematical DNA shape families

Develop this in parallel as a fixture-and-theory track, not as an excuse to
reintroduce the retired Gaussian or centroid-winding proxy.  The existing
`docs/helical-pipeline.md`, `docs/tube-sections.md`, `docs/THEORY_GAPS.md`,
and `docs/nucleosome-writhe.md` define the scope and known failure modes.

- [x] Define parameterized centerlines for B-DNA, A-DNA, Z-DNA, uniform
  superhelices/plectonemes, localized kinks, and wrapped nucleosome-like coils
  in `sht::geometry` (`docs/geometric-shape-families.md`).
- [x] Derive and export fixture tube-section observables for each family:
  component count `K(h)`, raw area/centroid/anisotropy summaries, helical
  twist, curvature, and signed mirror writhe
  (`results/geometric-shape-observables.csv`).
- [x] Add exact curvature references for uniform superhelices and high-
  resolution measured references for all fixture families; handedness and
  mirror transformations are recorded in the observables CSV.
- [x] Add closed/topology-preserving writhe references where available:
  planar circle `Wr=0`, a 400-point `(2,3)` torus-knot reference matching
  the independent `|Wr|≈3.5156` value, and exact mirror antisymmetry. Open
  nucleosome end effects remain explicitly separate.
- [x] Test identifiability limits called out in the docs: raw versus central
  moments, PCA versus Theorem-5 axis, axis obliquity, sampling/refinement,
  and component branch ambiguity. The fixture report records raw-vs-PCA
  obliquity and refinement deltas; coarse raw-axis searches can be highly
  oblique on simple helices, so no axis default is changed.
- [x] Keep these shape families as reproducible ground truth and sensitivity
  tests; all remain covered by the analytic integration suite, without
  promoting a biological interpretation.

## Biology-expansion track: base mathematics first

These tracks extend SHT features; they must not turn geometry-only outputs into
unsupported biological claims. Each predictive layer needs external labels,
held-out calibration, and uncertainty reporting.

### 1. Sequence energetics

- [x] Add validated A/C/G/T base features, reverse-complement handling, and all
  16 ordered base-pair-step counts (`sht::sequence`).
- [x] Implement a configurable DNA/DNA nearest-neighbour thermodynamic model
  with explicit temperature, salt, initiation, symmetry, and parameter units.
- [x] Propagate enthalpy/entropy parameter uncertainty to a reproducible
  free-energy interval; document that this is parameter uncertainty, not model
  calibration (`docs/sequence-energetics.md`).
- [x] Expose per-step thermodynamic contributions and an unequal-spacing axial
  energy-density profile with explicit endpoint terms; verify integration and
  reverse-order invariance before any SHT coupling (`sht::sequence`).
- [x] Implement keyed sequence-to-residue-height mathematics with explicit
  `ResidueKey` chain/residue/insertion identity; preserve missing, duplicate,
  unknown-base, and missing-height states instead of inferring base identity
  from C4' geometry (`sht::sequence`).
- [x] Enforce monotone orientation, reverse-order support, complete-join
  energy conservation, and uncertainty-aware interpolation that never bridges
  an unmapped sequence step (`sht::sequence`; 88 tests pass).
- [x] Preserve explicit SHT provenance (`slice_index`, optional
  `component_index`, optional lineage node) on keyed geometry rows and joined
  energy steps; this is caller-supplied metadata, not base identity inferred
  from C4' coordinates.
- [x] Wire the keyed profile to concrete `HelicalProfile` slice/component
  provenance through caller-supplied assignments; validate slice/component and
  lineage indices while keeping geometry base-agnostic.
- [x] Generate and audit explicit residue-to-section assignments, including
  slice/component/lineage provenance, then run joined profiles on a ten-entry
  real-structure panel (`results/sequence-sht-*.csv`; 1,046 residues,
  2,052 mapped step rows, no ambiguous assignments in this panel).
- [x] Run first external calibration against 40 two-state DNA/DNA duplexes
  transcribed from SantaLucia et al. (1996) Table 2 with deterministic
  five-fold out-of-fold reporting; raw held-out MAE 0.33950 kcal/mol and RMSE
  0.45488 kcal/mol (`docs/sequence-sht-calibration.md`).
- [x] Add an independently sourced Sugimoto et al. (1996) cohort: 49
  non-overlapping Table-2 rows with the source-reported common `±0.1 kcal/mol`
  `ΔG°₃₇` error, freeze `row_index mod 5` held-out folds, rerun raw and
  out-of-fold calibrated metrics, and document interval coverage and limits
  (`docs/sequence-sht-calibration.md`,
  `results/sugimoto1996-calibration/`). The affine correction is not promoted
  because it worsens held-out MAE/RMSE.
- [x] Add a modern independent sequence-energy cohort with replicate-derived
  uncertainty: 26 external Array Melt DNA hairpin rows with published
  combined bootstrap `dG_37_se`, a frozen row-index-mod-5 split, and a domain
  audit (`results/external-dna-arraymelt-2025.csv`,
  `results/arraymelt2025-audit/`). The duplex model fails out of domain
  (raw MAE 23.60580 kcal/mol), so no correction or biological interpretation
  is promoted.
- [x] Add an additional independent duplex DSC check from Fish et al. (2007)
  with per-construct Table-2 variance-derived SD, frozen folds, and explicit
  mismatch/duplicate limitations (`results/fish2007-audit/`).
- [x] Add a fail-closed intake contract for a modern *duplex* cohort: source
  rows must carry raw replicate-level ΔG labels/SD before they can be routed
  into duplex calibration (`sht::replicate`). Hairpin rows are rejected from
  that claim.
- [x] Populate that contract with a public modern duplex raw-replicate dataset
  before treating the hairpin domain audit as duplex calibration. The public
  Rangadurai et al. delta-melt repository contributes 32 distinct per-melt
  fitted-energy rows across 10 native `scaf2` contexts (3–5 replicates each);
  six source-documented non-two-state contexts are excluded. The Rust
  validator emits sample SDs and the held-out run gives raw MAE/RMSE
  0.69622/0.95835 kcal/mol with 9/10 combined interval coverage
  (`results/external-dna-duplex-delta-melt-replicates.csv`,
  `results/external-dna-duplex-delta-melt-benchmark.csv`,
  `results/delta-melt-calibration/`, `scripts/build_delta_melt_replicates.py`,
  `src/bin/replicate-cohort.rs`). The full scaffold sequence is explicitly
  reconstructed from Figure 8A and the three-base context is retained as an
  audit field; this small motif panel does not change defaults. The 2024 ACS
  Omega mean ± SD-only tables remain rejected and are not expanded into
  synthetic replicate rows.

### 2. Protein binding

- [x] Add protein-coordinate ingestion and explicit DNA–protein chain/entity
  selection, preserving first-model and alternate-location contracts
  (`io::protein`).
- [x] Derive contact maps, atom/residue distances, interface occupancy,
  directional surface-accessibility proxies, and element-charge proxies with
  units and explicit missing-data flags (`sht::protein`).
- [x] Require experimentally labeled binding data for any binding predictor;
  `sht::function::evaluate_binary` accepts observed labels only, and
  `validate_group_disjoint` can be run independently for protein and sequence
  group keys. No unlabeled binding predictor is shipped.

### 3. Biological function

- [x] Define supervised targets separately (nucleosome positioning,
  transcription-factor binding, accessibility, or other assay) and freeze
  group-disjoint train/validation/test splits before fitting
  (`sht::function`).
- [x] Combine SHT geometry, sequence energetics, and protein/interface features
  only through an explicitly supplied `CalibratedLinearModel`; coefficient
  fitting remains caller/labeled-data controlled and geometry descriptors are
  never labeled as biological function (`sht::function`).
- [x] Implement calibration-bin, confidence/coverage, and explicit calibrated
  model evaluation reports (`sht::function`).
- [x] Populate a label-gated function report with experimentally labeled
  sequence-only ablations, group-disjoint holdout, and independent yeast
  nucleosome-map replication; C4' geometry/protein-interface blocks remain
  explicitly `not_evaluable` and no functional claim is made
  (`results/external-nucleosome-function-cohort.csv`,
  `results/function-nucleosome-ablation.csv`, `docs/protein-function-features.md`).

### 4. Open-DNA writhe

- [x] Record the mathematical boundary: absolute closure-independent writhe
  is not defined for a generic open curve.
- [x] Preserve relative/matched-curve writhe, closure-ensemble intervals, and
  Fuller/Maggs homotopy diagnostics as separate estimands with admissibility
  checks and an explicit non-identifiable verdict (`results/closure-identifiability.md`).
- [x] Add a reusable shared-endpoint/shared-tangent relative-writhe API when a
  physical closure map is supplied, with analytic mirror and reversal
  fixtures (`sht::writhe::shared_closure_relative_writhe`).
- [x] Add deterministic tangent-closure ensemble sampling with a declared
  extension-length prior and sensitivity CSV; the mean is explicitly not
  called closure-independent writhe
  (`results/wrapped-nucleosome-closure-ensemble.csv`).

### 5. Sequence-dependent superhelical-apex audit

- [x] Audit the supplied hard dataset: 6,000 downloaded structures, 1,813
  nonredundant records, and 1,008 curated two-strand DNA duplex records;
  preserve the three mixed/invalid-chain exclusions explicitly.
- [x] Run the Rust paper-tube engine and independent sequence-energy join on
  all 1,008 curated records at 32 slices and 0.50 Å; retain component-free
  `K(h)`, projected axis-winding, and residue assignment provenance.
- [x] Define an operational apex only for `max K(h)>2`, and report exploratory
  sequence-energy alignment separately from the strict monotone
  residue-to-axis assignment gate (`scripts/hard_apex_cohort.py`).
- [x] Bootstrap structure-level alignment and show that the apparent cohort
  correlation is not a valid causal result because most multipass records have
  mixed axial order; only two ordered multipass records remain.
- [x] Identify and run the four directly deposited supercoiling candidates
  (`8SZW`, `8T02`, `8T00`, `1ZYF`) at PCA and raw Theorem-5 axes, with coarse
  and refined raster resolutions.
- [x] Cross-check convergence: all four PCA candidates fail the prespecified
  numeric gates; raw-axis refinement changes the selected axis/height grid
  and cannot be compared as a converged profile.
- [x] Record the verdict as **inconclusive/no causal support** and freeze the
  required next dataset properties: sequence-matched supercoiled constructs
  or snapshots, contour-based mapping for looped DNA, straight controls, and
  independent apex labels/energetics (`results/hard-superhelical-apex.md`).

### 6. Contour-aware supercoiling follow-up

- [x] Implement `sht::contour_slice_assignment`: every SHT slice retains all
  ordered residue-segment crossings; component candidates and lineage IDs are
  retained as multi-valued evidence instead of forced nearest assignments.
- [x] Add max-`K` contour apex windows with per-strand residue-index ranges,
  interval counts, ambiguity counts, and birth/death/merge/split event labels.
- [x] Add synthetic looped/plectoneme fixtures proving that repeated projected
  heights retain multiple contour intervals and fail closed on invalid settings.
- [x] Add `contour-apex` CLI and section/apex CSV exports for PCA and raw
  Theorem-5 axes (`src/bin/contour-apex.rs`).
- [x] Reprocess `8SZW`, `8T02`, `8T00`, and `1ZYF` at 32×0.50 Å and
  64×0.25 Å PCA grids, plus raw Theorem-5 at 32×0.50 Å; preserve outputs in
  `results/hard-superhelical-contour/`.
- [x] Confirm the contour result remains non-causal: PCA apex windows are
  resolution-sensitive, raw/PCA axes differ by roughly 85–89°, and no
  sequence-matched straight control exists for an identifiable signed `ΔWr`.

### 7. Sequence-vs-supercoiling external benchmark

- [ ] Ingest the published single-molecule plectoneme-density labels once the
  corresponding-author raw table is supplied, preserving 250-bp binning,
  sequence identity, relaxed controls, insert/mutation controls, and replicate
  counts. (Construct metadata is complete below; no plotted values are
  substituted.)
- [x] Add a fail-closed benchmark manifest/import contract and record the
  source-paper access state without fabricating unavailable density values
  (`shtdna-core/results/external-plectoneme-benchmark-manifest.csv`,
  `shtdna-core/results/external-plectoneme-benchmark/benchmark-status.md`).
- [x] Audit the article, additional-files index, public model repository, and
  public analysis repository for machine-readable measured densities; record
  the negative result in
  `shtdna-core/results/external-plectoneme-source-audit.csv`.
- [x] Add branch-aware sequence-energy interpolation for wrapped/mixed axial
  profiles. It preserves every monotone contour candidate instead of forcing a
  single nearest height, emits aggregate/component branch CSVs, and runs on
  the ten-structure manifest; nucleosomes correctly expose 9–10 candidates per
  ambiguous slice (`shtdna-core/results/sequence-branch-audit/`).
- [x] Add a regression test over the checked-in branch CSV so wrapped
  nucleosomes cannot silently regress to one-valued or malformed energy joins
  (`shtdna-core/scripts/test_sequence_branches.py`).
- [x] Check the eLife peer-review response for the reported extra GC/curvature
  control measurements; it confirms those experiments were added to figures,
  but still supplies no machine-readable per-bin table.
- [x] Audit the version-of-record figure links and download assets directly;
  they expose rendered plots plus five DOCX files, not source-data rows
  (`shtdna-core/results/external-plectoneme-figures-audit.md`).
- [x] Recheck public search results for an e36557 CSV/source-data attachment;
  results still resolve only to article/figures/PDF and public code, recorded
  as `public_search_recheck` in the source audit.
- [x] Search DOI-linked public archives (Dryad/Zenodo/indexes); no dataset
  record exists, so raw-label access remains an author-request dependency
  (`archive_search_recheck` in the source audit).
- [x] Download and inspect all five public eLife supporting DOCX files; the
  transparent-reporting form explicitly says no source data were deposited,
  and file hashes/contents are recorded in
  `shtdna-core/results/external-plectoneme-supporting-file-audit.md`.
- [x] Recheck complete public GitHub repository trees for hidden label assets;
  `Plectoneme_analysis` has no density-data files and
  `Plectoneme_prediction` exposes only `DinucleotideParameters.csv`.
- [x] Recheck the version-of-record PDF data-availability and acknowledgements;
  it points to the manuscript/supporting files and directs reported-data access
  to the corresponding authors upon request, with no numeric density table
  attached (`version_record_data_statement` in the source audit).
- [x] Audit the public GEO C. elegans genome-wide supercoil map
  (`GSE153372`). It provides processed sequencing tracks, not plectoneme-density
  labels or C4′ geometry, so it is retained as context and not substituted into
  the SHT benchmark (`geo_gse153372` in the source audit).
- [x] Add a requirement-by-requirement completion audit that cites the
  implemented contracts, verification suites, and the exact external-data
  gates still preventing a biological verdict
  (`results/external-plectoneme-completion-audit.md`).
- [x] Audit the newly present local `DiscoveryMode/trajectory_points.csv` and
  reject its PC1/PC2 point cloud as a non-C4′ surrogate; record the evidence
  instead of routing it into SHT (`results/discoverymode-trajectory-audit.md`).
- [x] Run the referenced deposited 1BNA C4′ duplex as a genuine straight-DNA
  contour control at 32×0.50 Å and 64×0.25 Å for PCA and raw Theorem-5 axes;
  record the persistent raw-axis `K=3` artifact without changing defaults
  (`results/discoverymode-control/1BNA-contour-control.md`).
- [x] Expose straight-control validity as an optional benchmark gate with
  `straight_control_ok` and raw control diagnostics; an explicit failed gate
  now yields `tube_model_limitation_gate_failure`.
- [x] Expand the deposited straight-DNA control to `1BNA`, `102D`, and `111D`
  at both resolutions and both axes; PCA stays at `K=2`, while raw-axis
  multipass/apex artifacts recur across the panel
  (`results/straight-control-panel/straight-control-panel.md`).
- [x] Implement the published intrinsic-curvature/dinucleotide baseline with
  explicit parameter provenance and uncertainty; do not call AT-content alone
  a curvature model.
- [x] Implement the Balasubramanian-parameterized direction/twist/wedge path,
  40–120-bp tangent-angle profile, compliance-weighted propensity, and an
  explicitly named deterministic/sensitivity-envelope uncertainty state
  (`shtdna::sht::plectoneme`, `curvature-baseline`).
- [x] Audit the transform convention against the public Igor listing, add a
  regression that a straight dinucleotide step advances by one rise, make
  finite-handle effects opt-in for insert-only sequences, and regenerate the
  checked-in profiles from the port (`results/external-plectoneme-model-port.md`).
- [x] Extract the paper's named insert/mutation/control sequences from
  Supplementary file 2 and run the sequence baseline; retain model-only
  profiles (including 1600-bp resolution smoothing) and top-bin summaries
  without treating plotted density as raw data
  (`results/external-plectoneme-constructs.csv`,
  `results/external-plectoneme-curvature-summary.csv`).
- [x] Record the model-only design sanity check: the published `curved250`
  sequence has a larger 250-bp score contrast than the checked-in AT/control
  rows; keep this explicitly separate from experimental/SHT evidence
  (`results/external-plectoneme-model-sanity.md`).
- [x] Preserve the published construct/control classes, figure provenance,
  and caption replicate counts separately from missing density values
  (`results/external-plectoneme-construct-metadata.csv`).
- [x] Define a held-out sequence split and bootstrap confidence intervals for
  plectoneme-density prediction, localization error, and event enrichment;
  summary output now carries intervals for baseline, SHT, and each paired
  difference. Duplicate construct labels are grouped by exact sequence
  identity to prevent train/test leakage.
- [x] Implement the deterministic construct-level holdout, Spearman/local-
  peak/event metrics, and bootstrap CI for `SHT − intrinsic-curvature`; the
  evaluator rejects incomplete score joins and bins beyond the supplied full
  sequence, and emits an insufficiency verdict when either score table is absent
  (`scripts/plectoneme_benchmark.py`).
- [ ] Run fixed-sequence/fixed-linking-number/fixed-force trajectories through
  the validated C4′ coordinate adapter; reject unlabeled bead/phosphate
  coordinates as C4′ surrogates.
- [x] Add a matched multi-model C4′ adapter that verifies residue identity and
  ordering across models and rejects phosphate/bead-only coordinate files
  (`shtdna::io::trajectory`, with fail-closed tests). Actual fixed-Lk/fixed-
  force trajectories are still awaiting a supplied C4′-labeled dataset.
- [x] Accept legacy PDB input by normalizing `ATOM` records into the shared
  mmCIF `_atom_site` loop. Single structures dispatch through
  `io::read_structure`, and multi-model PDB trajectories pass the same
  model/residue-identity gate (`src/io/pdb.rs`).
- [x] Include canonical base/component identity in the trajectory key; a model
  that swaps DA/DT/etc. now fails fixed-sequence validation instead of passing
  on coordinates and residue numbers alone (`src/io/trajectory.rs`).
- [x] Expose the accepted trajectory's two residue-ordered canonical strand
  sequences directly from the Rust adapter; unknown/noncanonical components
  fail closed rather than being inferred from coordinates
  (`C4PrimeTrajectory::canonical_sequences`).
- [x] Add a fail-closed trajectory metadata handoff (sequence hash, explicit
  C4' atom name, linking number or sigma, force, condition, and source) plus a
  template/test; keep it separate from the Rust coordinate gate
  (`scripts/trajectory_manifest.py`).
- [x] Audit a public oxDNA plectoneme simulation source with reported fixed
  superhelical-density/force conditions; its supplementary PDF/MOV assets do
  not contain downloadable C4′ coordinates, so the trajectory gate remains
  honestly data-blocked (`results/external-trajectory-source-audit.csv`).
- [x] Identify and audit the public York AMBER atomistic supercoiling archive
  (362-bp construct, σ grid, 0–1 pN force grid) as the next trajectory
  candidate; leave it unvalidated because its 619-MB download currently hits
  HTTP 403/Cloudflare (`results/external-trajectory-candidate-audit.md`).
- [x] Identify and audit the York all-atom plectoneme archive (2.09-GB
  `simulation_trajs_and_inputs.tar.gz`) as the higher-priority plectoneme
  trajectory candidate; leave it unvalidated because its direct download also
  returns HTTP 403/Cloudflare and its C4' content/condition metadata are not
  yet verified (`results/external-trajectory-candidate-audit.md`).
- [x] Query both York DOI records for alternate content URLs or mirrors; no
  `contentUrl` is exposed, so the HTTP-403 archive blocker is documented as a
  repository-access issue rather than a missed DOI link
  (`results/external-trajectory-candidate-audit.md`).
- [x] Re-audit public Zenodo supercoiling archives. The 2025 record exposes a
  2.0-GB oxDNA trajectory archive and the earlier record exposes a 781-MB
  oxDNA archive; both are explicitly rejected by the C4′ adapter because
  coarse-grained nucleotide sites are not atom-labelled C4′ coordinates
  (`results/external-trajectory-source-audit.csv`).
- [x] Fetch and inspect the eLife version-1 supplementary ZIP directly, rather
  than relying only on the page index. The 11-member archive contains PDFs,
  DOCX files, and video but no numeric 250-bp density rows, per-molecule
  traces, or C4′ coordinates; preserve the blocked verdict and do not
  digitize plots (`results/external-plectoneme-supporting-file-audit.md`).
- [x] Identify the York IHF minicircle archive as an additional atomistic
  candidate: fixed 336-bp sequence, ΔLk = −2…+3, with/without IHF. Keep it
  blocked until the 480-MB archive is downloaded and its C4′ model/order
  invariants pass (`results/external-trajectory-candidate-audit.md`).
- [x] Re-probe all three York archive URLs directly. Each still returns an
  HTTP-403/Cloudflare HTML challenge, including the smallest 480-MB IHF archive;
  no archive bytes were obtained and no trajectory was passed to the adapter
  (`results/external-trajectory-candidate-audit.md`).
- [x] Inspect the 2024 COMBI-Tweez Nature Communications source-data ZIP and
  Zenodo record `7786636`. Both expose tweezers traces/microscopy but no C4′
  coordinate files and no 250-bp measured density table, so neither the
  trajectory nor plectoneme-label gate is closed
  (`results/external-supercoil-context-audit.md`).
- [x] Run a real atomistic protein-bent static-control panel through contour
  assignment: 1IHF (IHF-bound duplex), 5J0N (IHF/integrase-bound long duplex),
  and 5J0O (protein-bent short-DNA control). Preserve component/lineage CSVs
  and multi-valued contour apex windows. Classify these as geometry sanity
  controls only; they are not trajectories and cannot identify `ΔWr`
  (`shtdna-core/results/ihf-sht-controls/ihf-sht-control-panel.md`).
- [x] Add a reproducible raw-CSV validator for the static panel; it recomputes
  `K`, multipass fraction, contour intersections, component hits, and apex-row
  presence, and hard-fails if the checked-in aggregate drifts
  (`shtdna-core/scripts/validate_ihf_controls.py`).
- [x] Put the static-panel validator under the normal Python test discovery so
  future exporter changes cannot silently invalidate the checked-in control
  summary (`shtdna-core/scripts/test_ihf_controls.py`).
- [ ] Compare contour-aware SHT apex windows against the intrinsic-curvature
  baseline on supplied matched controls, with refinement, mirror, and
  axis-stability gates (data-dependent; the four-structure smoke run is not
  this comparison).
- [x] Add an ambiguity-preserving contour-score adapter that maps every
  section interval through an explicit residue-index/base-position table into
  250-bp benchmark bins; repeated contour intervals are retained and missing
  mapping endpoints fail closed (`scripts/contour_score.py`).
- [x] Attempt the real hard-structure contour/SHT-to-curvature join with the
  paper's default 40–120-bp windows; all deposited strands are only 12–27 bp,
  so the baseline correctly fails closed at its 130-bp minimum rather than
  using shortened, non-paper windows (`results/hard-superhelical-sequence/curvature-join-audit.md`).
- [x] Harden the contour mapping intake: reject empty/negative keys and any
  structure entry that maps to multiple benchmark constructs; test intervals
  crossing a 250-bp boundary remain present in both bins rather than being
  collapsed (`scripts/contour_score.py`, `scripts/test_contour_score.py`).
- [x] Preserve exact raw/mapped contour intervals and touched-bin counts in
  the score audit, so future experimental joins remain slice-traceable rather
  than only aggregate (`scripts/contour_score.py`).
- [x] Add an explicit assignment-audit → contour-mapping builder and run the
  adapter on the four hard structures as a structural smoke test; keep this
  local-residue-index run separate from the unpublished 250-bp experiment
  (`scripts/build_contour_mapping.py`,
  `results/hard-superhelical-contour/sht-score-pca-32.csv`).
- [x] Wire the comparison schema, refinement/mirror/axis gate fields, and
  predeclared verdict logic into the benchmark evaluator; a supplied SHT score
  table without all three passing gates is rejected as a tube-model failure,
  an explicit `convention_sign_ok=false` is classified as
  `falsified_geometric_convention`, incomplete score joins fail closed, and no
  comparison is claimed until raw labels and matched scores exist.
- [x] Add an explicit trajectory-provenance gate to the external comparison:
  every construct must carry `trajectory_adapter_ok=true` and a non-empty
  `trajectory_source`, otherwise the evaluator returns
  `inconclusive_missing_trajectory_adapter`. This prevents a future static or
  hand-entered score table from bypassing the validated C4′ adapter.
- [x] Exercise the complete CSV-to-verdict CLI path with a clearly synthetic
  20-construct fixture; verify audit-row counts, gate joins, metrics output,
  and an inconclusive no-incremental-value status without treating the fixture
  as experimental evidence (`scripts/test_plectoneme_benchmark.py`).
- [x] Make blocked runs overwrite `benchmark-metrics.csv` with an explicit
  blocked status, preventing stale successful-comparison metrics from being
  mistaken for a result.
- [x] Apply the same stale-output protection to malformed-input runs; invalid
  label/score schemas now replace prior audit/metrics artifacts with explicit
  `invalid_input` status rows.
- [x] Reject negative baseline/SHT scores at intake; both published curvature
  propensity and SHT excess multipass occupancy are non-negative observables
  (`scripts/plectoneme_benchmark.py`).
- [x] Require an explicitly named relaxed/nicked control class before running
  the external statistical comparison; uncontrolled label tables now return
  `inconclusive_missing_relaxed_controls` (`scripts/plectoneme_benchmark.py`).
- [ ] Apply the predeclared verdict: support only if SHT improves held-out
  prediction with CI excluding zero; otherwise classify as inconclusive,
  tube-model limitation, or falsified convention.
- [x] Freeze `blocked_raw_labels_unavailable` as the current result. The source
  paper's raw measured density table is not in this checkout, so the final
  biological verdict remains pending data access rather than being guessed.
- [x] Add a precise author-data request schema so the remaining gate can be
  closed without figure digitization or proxy labels
  (`results/external-plectoneme-data-request.md`).
- [x] Check in header-only label/SHT templates so supplied author data can be
  ingested without schema guessing (`results/external-plectoneme-*.template.csv`).

Current run status (2026-11-19): the published sequence model, explicit
250-bp bin conversion, ambiguity-preserving contour score, validated C4'
trajectory adapter, and construct-level refinement/mirror/axis gate contract
are implemented and tested. The straight-control gate is now explicit; the
deposited 1BNA/102D/111D controls stay at K=2 under PCA, while raw-Theorem-5
creates recurring K≥3/apex artifacts (up to 84.4% multipass in 102D), so this
is a model diagnostic rather than biological evidence. The contour mapping intake additionally rejects
mixed construct identity within one structure entry and preserves bins
crossed by an ambiguous interval. Public-code/source audit (19 checked records)
still finds no numeric
experimental plectoneme-density table: the eLife API/XML exposes only five
DOCX supporting files plus rendered figures, and no machine-readable density
attachment. The direct eLife version-1 supplement ZIP was fetched and inspected
as an 11-member archive; it adds no numeric density table, per-molecule trace,
or C4′ coordinates. Three York all-atom candidates are now recorded: a plectoneme
archive, a fixed-sequence/σ/force AMBER archive, and a 336-bp IHF minicircle
archive. The repositories are blocked or not yet downloaded, and their C4′
contents therefore remain unverified. Therefore the
remaining unchecked items are data-dependent by design; no biological
support/falsity claim is permitted until the raw labels and a validated
trajectory are supplied. The York plectoneme archive is now the first archive
to request because it is directly targeted at plectoneme trajectories, but it
is not evidence until the C4' adapter passes. Two public Zenodo oxDNA archives
were also found and rejected: they provide real supercoiling trajectories but
no C4′ atom labels, so no bead-to-C4′ substitution is permitted. The
version-of-record PDF was also rechecked: it directs reported-data access to
the corresponding authors
upon request, consistent with the public-file audit and the blocked benchmark.
The four hard superhelical CIFs were also attempted against the published
curvature baseline; their 12–27-bp strands fail the 130-bp minimum, so no
short-window substitute or local biological comparison is reported.
The new atomistic static-control panel now runs 1IHF, 5J0N, and 5J0O through
the contour-aware exporter. It confirms residue-window emission and exposes a
useful negative-control distinction: protein-bent coordinates can produce raw
`K≥3` sections (especially 5J0N) without being evidence of a plectoneme. These
rows therefore remain geometry-only; they do not relax the matched-control,
raw-label, or trajectory gates and do not change any defaults.
The sequence join now also emits branch-aware candidates for mixed wrapped
profiles. The ten-structure run maps 120/128, 122/128, and 124/128 slice rows
for 3O62, 1KX4, and 1KX5 respectively, retaining up to ten candidates per
height instead of marking all nucleosome slices insufficient. This improves
mathematical coverage but is still not an external sequence-supercoiling
comparison.

## Protein-geometry track: analytic backbone fixtures only

No deposited protein structures are routed into SHT, no side-chain or
hydrogen-bond model exists, and no sequence-energetics layer transfers.
This track runs analytic Cα-like traces through the existing tube
rasterizer as geometry-only fixtures, with no biological claim.

- [x] Add analytic single-chain alpha-helix and two-chain coiled-coil
  constructors with independent superhelix/local handedness signs and
  fail-closed parameter validation (`sht::geometry`; defaults are canonical
  Cα values, compressed coil pitch is an explicit stress choice).
- [x] Cover constructor contracts with unit tests: order, canonical
  radius/rise, exact chain opposition and superhelix-centreline recovery,
  exact mirror operation, and degenerate-parameter rejection.
- [x] Cover rasterizer contracts with a dedicated geometry-only integration
  suite (`tests/protein_geometry.rs`, Rust only): helix ten-turn winding,
  exact mirror sign reversal, single-tube `K=1` with oblique-ellipse area,
  coil multipass sections, mirror multipass preservation, natural
  handedness separation (negative superhelix pitch, +1/3.6 local slope),
  and rigid-rotation stability. DNA twist units are never asserted.
- [x] Document fixture scope and the non-transfer boundary in
  `docs/geometric-shape-families.md`.
- [x] Add a Cα-trace adapter and tube-section profiler for real backbones
  (`sht::backbone`, `src/bin/protein-sections`, CIF+PDB intake, fail-closed
  ordering/duplicates; Rust only, no DNA layers).
- [x] Run a six-backbone geometry control panel (2ZTA, 1MBN, 1TEN, 1BPI
  deposited; AF-P03069-F1 and AF-P42212-F1 v6 predictions; 1.1 MB total):
  2ZTA is uniformly `K=2`, all others multi-thread with refinement-stable
  maxima (`results/protein-backbone-controls/`).
- [x] Record the negative-control verdict: beta-sheet 1TEN reaches `K=9`
  (mode 7), so section multiplicity alone does not discriminate helical
  from beta topology; no replacement observable is promoted without labeled
  benchmarks.
- [x] Add per-lineage-thread anisotropy-phase and centroid-orbit profilers
  with slope/linearity gates, a two-density convergence audit, and a
  minimum-spanned-turns rule (`sht::thread`, `tests/thread_phase.rs`;
  fixture-accepted including mirror and aliasing regressions; the audit
  caught a halved-angle bug and an aliased wrong-sign ramp before release).
- [x] Rerun the six-backbone panel with the hardened classifier: zero
  helical-class threads on all entries. Axis-aligned helices are silent
  (near-circular sections), superhelical winding dominates centroid orbits
  (2ZTA: radius 3.1–3.4 Å, slope −0.013), and the closest real approach (a
  37-node 1MBN orbit thread) fails convergence. Specificity holds;
  sensitivity on real folds is not demonstrated
  (`results/protein-backbone-controls/`).
- [x] Add hierarchy-aware residual twist: rotation about the smoothed
  (7-residue) axis per 13-residue window, gates fixed on fixtures
  (|slope| ≥ 0.15 turns/residue, R² ≥ 0.85; helix/strand/mirror/coil,
  including superhelix see-through). Windowed residual fractions validate
  on the panel under thresholds fixed before the run (helical ≥ 0.40,
  beta < 0.15): 2ZTA 1.00/1.00, 1MBN 0.74, 1TEN 0.13, 1BPI 0.11, AF-GFP
  0.14 (thin margin, flagged), AF-GCN4 0.35 mixed as-is. Helical windows
  form long blocks on helical folds, scraps on beta folds.
- [x] Run the DSSP-labeled benchmark (`io::dssp` PDBe parser, `sht::eval`
  per-residue scoring, `dssp-score` CLI; all Rust, fail-closed mapping):
  2ZTA sensitivity 1.00, 1MBN 0.867 with zero sheet-FPs. Held-out split:
  1E0L passes (0.00 fraction, 0/12 sheet calls); 1R69 fails 0.1765 vs the
  0.40 bar — all five DSSP helices are 7–11 residues, slopes correct
  (0.19–0.27) but R² refuses at junctions. GFP-block verdict: AF 54–62
  block corroborated — deposited 1GFL fires at residues 54–75 over the
  DSSP short-helix cluster (exact sequence anchor); per-residue
  sensitivity 0.000 is a majority-vote artifact on sub-window helices,
  recorded as a method limitation with sheet specificity 111/117.
- [x] Run the short-helix held-out benchmark: fixture-accepted 9-residue
  windows (13,7 stays the panel record), four fresh structures, all
  predeclared w9 rules pass — 1R69 calibration 0.4364, 1VII 0.3571, 1HDD
  0.5306, 1CRN sheet-FP 0/4, 1L2Y 0.1667 as-is, beta regression holds
  (1TEN 0.1111, 1E0L 0.1034). Pooled per-helix detection: <6: 2/20
  (unstable), 6–8: 3/9, 9–12: 6/6, >12: 7/7 at w9. Recorded costs:
  sub-9-residue detection unreliable, GFP twisted barrel fires 16 sheet
  windows at w9 (boundary bleed + twisted-strand firing) versus 6 at w13.

## Decoy-discrimination track: CASP14 server models in a new sub-crate

New crate `shtdna-decoy` in a Cargo workspace; scoring stays Rust-only and
geometry-only. Observable: `d = |model − native| residual helical fraction`.
Verdict: bootstrapped Spearman(d, TM-score) < 0 with CI excluding zero.

- [x] Add workspace plus `shtdna-decoy` (Spearman with average ties,
  paired-bootstrap CI reuse, `decoy-eval` join/verdict CLI; `--chains auto`
  for blank-chain CASP files; unit-tested, fail-closed on constant input
  and incomplete joins).
- [x] Run 300 CASP14 server models (first 100 alphabetically per target:
  T1024/T1025/T1026) with local TMalign Chain_2-normalized labels; 300/300
  joined, 0 missing. Pooled rho −0.396 CI [−0.505,−0.279] supports;
  per-target T1024 and T1026 support, T1025 inconclusive-positive.
- [x] Resolve T1025 by mechanism: native resolves 12–268 while models build
  1–268; restricting to shared residues collapses +0.242 to +0.051 (≈ 0),
  consistent with a uniformly near-native set (median TM 0.866, ceiling
  effect). Recorded as post-hoc diagnostic, not part of the predeclared
  verdict (`results/decoy-benchmark/`).
- [x] Run the beta-heavy expansion panel (T1027 mixed, T1038/T1049 beta,
  alphabetical walk with single-chain 80–400-res and sub-0.15 rules
  recorded): T1027 supports (-0.216, CI excludes zero); T1038 flat null
  (+0.017, range-compressed, reference mismatch ruled out by shared-range
  retest); T1049 inconclusive near-miss (-0.185, CI crosses by 0.014).
  Pooled-new-three and grand-pooled (600) both support. T1067 postscript:
  top-quartile models 72.8% helical in N-terminal residues absent from the
  native coordinates versus 16.9% in the shared region — the positive sign
  tracks real extra structure SHT cannot adjudicate.

## Decoy-panel expansion: beta-heavy folds and the 6–8 short-helix floor

Goal: falsify-or-confirm the decoy discriminator where it is weakest —
beta-heavy folds (the d-metric has never seen a beta-majority target) plus
the 6–8 residue short-helix floor — reusing the frozen residual-twist +
d-metric machinery without retuning it.

Success criteria:

- A wider CASP panel (≥2 beta-heavy targets, ≥1 mixed, existing 3 kept)
  scored end to end with the frozen w13/w9 gates; per-target and pooled
  Spearman(d, TM) reported with 95% CIs.
- A short-helix verdict: detection rate for 6–8-residue DSSP helices,
  predeclared bar included.
- Either the claim survives on new data (publishable) or it breaks in a
  documented way (also publishable). Both outcomes close the goal.

Approach: no new observables, no gate changes. The instrument is frozen;
only the test set expands.

- [ ] Select targets with no cherry-picking: next CASP14 full-length
  targets alphabetically after T1026 that satisfy single chain, 80–400
  residues, with at least one beta-majority target confirmed by its native
  residual fraction (< 0.15) before running models. Record the selection
  rule and the first-alphabetical candidates considered.
- [ ] Download natives and server-prediction tarballs (same source as
  before); native helical fractions via `protein-sections
  --residual-csv`; TM-scores via local TMalign, Chain_2-normalized, same
  script pattern.
- [ ] Predeclare per-target expectations in the report before running
  models. d-metric: Spearman < 0, CI excludes zero (all targets — the
  metric is class-agnostic by construction). Window-fraction bar only for
  helix-containing targets (≥ 0.40 w13); reported as-is for beta targets.
- [ ] Run the batch. Same `run-decoys.sh` pattern: first 100 alphabetical
  models per target, ≥ 90 joined gate or stop, failures counted loudly.
- [ ] Short-helix floor. Pool all DSSP helices of length 6–8 across old +
  new structures; report detection rate at w9 with a predeclared bar
  (≥ 0.50). Below that, the floor stands at 9 residues.
- [ ] Record. Extend `results/decoy-benchmark/decoy-benchmark.md` with the
  new panel table and verdict; ToDo track entry; no defaults or gates
  change regardless of outcome.

Validation: `cargo fmt --check`, `cargo clippy --all-targets -- -D
warnings`, `cargo test --workspace --all-targets`, `python3 -m pytest
scripts -q` — all green. Reproducibility: rerun one target's decoy-eval
and diff against checked-in per-model CSVs (byte-identical). Cross-check:
pooled Spearman recomputed with the independent implementation (must match
to 4 decimals). Highest-risk step: the beta-heavy targets — if d fails to
correlate there, the metric is helix-specific and the claim narrows
accordingly.

Risks: beta-majority CASP14 targets may have few clean single-chain
candidates (document substitutions); short 3_10 helices may behave
differently at w9 (stratified reporting flags mismatches); York/archive
gates stay blocked and out of scope.

## Decoy short-helix floor verdict (pooled w9 per-helix detection)

- [x] Add per-helix detection (`sht::eval::score_helices`, `--helix-csv`)
  and rerun all deposited structures at w13 and w9 with provenance files.
- [x] Pooled verdict: w13 detects >12 (7/7) and 9–12 only 2/6; w9 restores
  9–12 to 6/6 while long helices stay perfect and no sheet-FP appears on
  1TEN/1E0L/1CRN at either window.
- [x] Record costs: sub-9-residue detection unreliable (w9 <6: 2/20 with
  unstable members; 6–8: 3/9 — the floor stands at 9); GFP twisted barrel
  fires 16 sheet windows at w9 versus 6 at w13 (boundary bleed plus
  twisted-strand firing).

## Hardening backlog (post-review)

Ranked follow-up list from the deep core review. Items 1–2 are done;
the rest remain open unless the full Rust/Python gate says otherwise.

- [x] **Harden mmCIF reader.** Parse every `_atom_site` loop in file
  order, merge compatible schemas (column order may differ), and fail
  explicitly on incompatible column sets. Reject truncated rows with an
  explicit `truncated _atom_site loop N row ... expected C columns`
  error instead of panicking on `row[col]`. Remove the dead first-model
  loop and discover the first model plus DNA chains in one pass. Tests:
  `truncated_atom_site_row_is_rejected_with_explicit_error`,
  `multiple_atom_site_loops_are_merged_in_file_order`,
  `incompatible_atom_site_loops_fail_instead_of_silently_dropping_data`.
- [x] **Freeze axis per convergence comparison.** `analyze_helical_with_axis`
  takes an optional fixed axis; `analyze_with_convergence` reuses
  `coarse.axis` for the fine raster and reports `coarse_axis`, `fine_axis`,
  and `axis_drift_radians`. `compare` refuses profiles whose axes differ
  by more than `ConvergenceCriteria::max_axis_drift_radians`. Tests:
  `convergence_freezes_axis_for_anisotropy_search`,
  `compare_rejects_axis_drift`.
- [ ] **Spatial index / incremental raster.** Bucket segments by height
  slab and XY cell; reuse grids across slices. Consider parallelism behind
  a feature flag while staying dependency-free.
- [ ] **Bound protein feature cost.** Replace the per-residue O(P²)
  neighbour scan with a KD-tree or grid hash; cache per-structure local
  counts independent of DNA residue. Add a large-complex benchmark.
- [ ] **Add CI.** At minimum `cargo fmt --check`, `cargo clippy
  --workspace --all-targets -- -D warnings`, `cargo test --workspace
  --all-targets`, and `python3 -m pytest scripts -q`, before the first
  commit.
- [ ] **Commit history.** Make the initial commit, then keep changes
  auditable.
- [ ] **Property/fuzz tests.** Random polylines, mirror/rotation
  invariants, malformed mmCIF/PDB. Use `proptest` only if the dependency
  policy allows; otherwise deterministic pseudo-random fixtures.
- [ ] **Document writhe interpretation prominently.** Add a one-page
  "do not read sign as handedness" note linked from `README.md` and
  `docs/nucleosome-writhe.md`.
- [ ] **Mark archive docs at top.** Add a visible
  `ARCHIVE — non-executable` banner to `docs/dna-model.md`,
  `docs/THEORY_GAPS.md`, and legacy result docs.
- [ ] **Sequence slice-height semantics.** Document the interpolation
  error bound; add a test comparing midpoint interpolation with exact
  slice-height evaluation.
- [ ] **External validation plan.** When plectoneme labels become
  available, run a pre-registered benchmark. Keep the status blocked
  until then.

## Kink–lineage pre-registered study

Protocol: `docs/kink-lineage-study.md` (frozen 2026-12-04, before scoring).
Claim: interior `K(h)` lineage merge/split events colocalize with geometric
kink peaks in protein-bound DNA more than chance.

- [x] Freeze claim, null, effect size, CI, power gate, split, and
  falsification rules before inspecting K(h) lineage results.
- [x] Add `src/sht/kink.rs`: paired C4' centerline, 3-residue smoothing,
  Menger curvature, peak/median prominence, and full-frame height→residue mapping.
- [x] Add `io::mmcif::declares_polypeptide` with a loop-aware test.
- [x] Add `src/bin/kink-lineage.rs`: deterministic exactly-two-chain batch,
  protein label, frozen SHT settings, per-structure and per-event CSV,
  explicit skip reasons, dependency-free threading.
- [x] Add `scripts/kink_lineage_analysis.py`: sha1 validation split,
  event-level observed-vs-null effect, cluster bootstrap CI, DNA-only
  control, interaction, permutation null, power gate, verdict.
- [x] Add Rust and Python tests for the frozen definitions.
- [x] Run a labelled non-hypothesis pilot on a few entries; validate output.
  The pilot exposed a many-to-one height-only mapping on 1AOI; the
  full-frame fix was documented in the protocol before cohort scoring.
- [x] Run the full cohort; write `results/kink-lineage/summary.json` and
  `report.md` with all skips and an honest PASS/FAIL/NO POWER verdict.
  Result: **FAIL**. 3,513 included, 1,139 interior merge/split events;
  validation primary effect -0.0737 (95% CI [-0.1990, -0.0055],
  permutation p = 1.0). No positive effect survived the boundary-corrected,
  interior-only, or circular-shift diagnostics.
- [x] Re-run the full Rust/Python gate after the study code lands.
  210 Rust tests, clippy `-D warnings`, fmt, and 41 pytest tests pass.

## Incremental-validity pre-registered study

Protocol: `docs/incremental-validity-study.md` (frozen 2026-12-04, before
primitive scoring).
Claim: C4′ centerline primitives add predictive information about the
protein-complexed label beyond mean curvature and length.

- [x] Freeze claim, `[10, 25]` window, features, model, split, permutation
  null, power gate, and verdict before scoring.
- [x] Add `src/sht/primitives.rs`: frame-invariant sharpness, curvature
  dispersion, discrete torsion, and bend-direction coherence; 7 tests.
- [x] Add `src/bin/shape-primitives.rs`: deterministic exactly-two-chain
  batch runner with explicit skip reasons.
- [x] Add `scripts/incremental_validity_analysis.py`: sha1 split, L2
  logistic regression on discovery, held-out validation, structure
  bootstrap, permutation null, ablations, verdict.
- [x] Add `scripts/test_incremental_validity_analysis.py`: 9 contract tests.
- [x] Run the full cohort and write `results/incremental-validity/`.
  Result: **PASS**. ΔAUC `+0.0519` (95% CI `[0.0321, 0.0719]`, permutation
  `p = 0.011`). Baseline AUC `0.790`, candidate `0.842`. Length-only AUC
  `0.784`, curvature-only AUC `0.505`: the gain is mostly over length, not
  curvature. The `16–25` stratum has only 9 free structures, so its negative
  ΔAUC is unstable. This is an association result on a confounded label; it
  does not validate kink detection, contact, flexibility, or causality.
- [x] Re-run the full Rust/Python gate after the study code lands.
  218 Rust tests, clippy `-D warnings`, fmt, and 50 pytest tests pass.
