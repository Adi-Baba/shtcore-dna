# External plectoneme benchmark contract

The sequence-side control is the intrinsic-curvature model used by Kim/Ganji
et al. The paper's Supplementary file 1 parameter table is implemented in
`sht::plectoneme` and the `curvature-baseline` binary. It uses ordered
dinucleotide direction, twist, wedge, and compliance values; AT content alone
is not accepted as a curvature model.

The implementation ports the public Igor model equations: the accumulated
homogeneous dinucleotide transforms generate the relaxed path and major-groove
frame; 40, 48, …, 120-bp windows use the endpoint-tangent
`asin(|t_plus × t_minus|)` curvature, smoothed compliance, and the eight
Boltzmann terms (`Z1`–`Z7`). The source listing expresses coordinates in a
row-vector wave convention; this Rust port applies the equivalent accumulated
inverse transform to column vectors and tests that a straight dinucleotide
step advances by one rise. Finite-handle end effects are opt-in because the
published insert sequences are not necessarily complete tether constructs.
For a complete construct, enable them with `--apply-end-effects` and keep the
handle/length values explicit (`--binding-handle-bp` and
`--average-plectoneme-length-bp`).

The benchmark importer is `scripts/plectoneme_benchmark.py`. Its label table
must preserve the paper's 250-bp bins, construct sequence, relaxed controls,
insert/mutation control class, replicate count, source, and figure provenance.
It fails closed on missing/ambiguous bases, malformed bins, duplicate rows,
negative densities/scores, bins extending beyond the supplied full-construct
sequence, absent score joins, and a missing explicitly named relaxed/nicked
control class. It computes a deterministic
sequence-level held-out split, Spearman localization metrics, event
enrichment, and bootstrap intervals for baseline, SHT, and paired differences
in Spearman prediction, localization error, and event enrichment. The held-out
split is keyed by exact sequence identity rather than construct label, so
duplicate sequence/control rows cannot leak across partitions. When an
SHT table is supplied, a separate construct-level gate table is mandatory; it
must report `refinement_ok`, `mirror_ok`, and `axis_stability_ok`. Missing or
failed gates are never silently dropped: missing gates yield an inconclusive
verdict, incomplete score joins yield an inconclusive verdict, and failed
gates yield `tube_model_limitation_gate_failure`. Any SHT comparison also
requires `trajectory_adapter_ok=true` and a non-empty `trajectory_source` for
every construct; absent or false values yield
`inconclusive_missing_trajectory_adapter`. An optional
`convention_sign_ok=false` field yields the predeclared
`falsified_geometric_convention` verdict rather than being folded into a
tube-model failure.

The checked-in status is `results/external-plectoneme-benchmark/`. The paper
does not deposit the raw measured density table in this checkout; it says the
raw data are available from the corresponding authors. Therefore the current
verdict is `blocked_raw_labels_unavailable`, not a positive or negative
biological result. Supplying the authors' CSV to the importer is the only
step needed to activate the statistical comparison.
When labels are absent, the importer also writes an explicit blocked
`benchmark-metrics.csv` status row, so stale comparison metrics cannot survive
an unavailable-data run. Malformed-input runs use the same replacement rule
with an explicit `invalid_input` status.

The five public DOCX supporting files were also downloaded and inspected. The
transparent-reporting form explicitly states that no source data were
deposited; the other four files contain parameters, sequences, or construction
materials only. See `results/external-plectoneme-supporting-file-audit.md` for
file hashes and the reproducible inspection record; no figure digitization is
used.

A separate public GEO series (GSE153372) maps genome-wide negative-supercoiling
signal in *C. elegans*. It is useful biological context, but it is a sequencing
track rather than the paper's 250-bp single-molecule plectoneme density and has
no matched C4′ geometry. It is audited but deliberately not substituted into
the SHT benchmark. Details are recorded in
`results/external-supercoil-context-audit.md`.

The CLI path is covered by a 20-construct synthetic fixture in
`scripts/test_plectoneme_benchmark.py`; that fixture verifies schema and
verdict plumbing only and is never written as benchmark data.

The direct figure/download audit is preserved in
`results/external-plectoneme-figures-audit.md`; rendered figure pixels are
not converted into proxy labels.

The requirement-by-requirement state is summarized in
`results/external-plectoneme-completion-audit.md`; it separates implemented
contracts from the two external-data gates that prevent a biological verdict.

The named DNA inserts from Supplementary file 2 are nevertheless available as
`results/external-plectoneme-constructs.csv`. They were extracted with
`scripts/extract_plectoneme_sequences.py` and scored with the published model;
`results/external-plectoneme-curvature-summary.csv` records the resulting
relative profiles (the checked-in run uses a declared 5% parameter-sensitivity
envelope, not a CI) after the paper's 1600-bp Gaussian-resolution smoothing.
For example, the designed `curved250` construct has a larger model-score
range than its short AT-control rows. This is a model-only sanity check, not
an experimental validation or an SHT result.

Caption-level construct classes, figure provenance, and reported replicate
counts are preserved in `results/external-plectoneme-construct-metadata.csv`.
Those counts describe the published cohorts; they are not substitute
measurements for the missing per-bin density values.

## Score-table contract

Baseline and SHT scores are joined by:

```text
construct_id,bin_start_bp,bin_end_bp,score
```

`scripts/contour_score.py` produces the SHT side of that contract from one or
more `contour-apex --csv` section files plus an explicit mapping table:

```text
entry_id,strand_index,residue_index,construct_id,base_position_bp
```

It scores excess multipass occupancy (`max(K-2,0)`) and retains every
intersected contour interval. It does not infer a construct sequence or map a
section to one nearest residue. Intake is fail-closed if a structure entry is
empty, has negative keys, or is assigned to more than one benchmark construct;
an interval crossing a bin boundary is retained in every touched bin rather
than silently assigned to one side. The optional audit CSV preserves the raw
interval encoding, mapped base-position intervals, and touched-bin count for
each source section.

`scripts/build_contour_mapping.py` can convert a residue-assignment audit into
that explicit mapping for structural smoke tests. Its residue-index fallback
is deliberately local to a deposited structure; the generated
`results/hard-superhelical-contour/sht-score-pca-32.csv` is therefore not a
published 250-bp benchmark result.

The same hard structures cannot supply the published curvature baseline:
8SZW, 8T02, 8T00, and 1ZYF contain only 12–27 residues per strand, below the
baseline's 130-bp minimum for its 40–120-bp windows plus 10-bp tangent span.
This rejection is recorded in
`results/hard-superhelical-sequence/curvature-join-audit.md`; shortened windows
are not substituted.

The benchmark comparison additionally accepts a gate table with this minimum
schema:

```text
construct_id,refinement_ok,mirror_ok,axis_stability_ok,trajectory_adapter_ok,trajectory_source
```

Optional validity/diagnostic columns (`convention_sign_ok`,
`straight_control_ok`, `axis_choice`, `refinement_delta`, `mirror_error`,
`axis_stability_delta`, `straight_control_max_k`,
`straight_control_multipass_fraction`, `straight_control_resolution_delta`,
and `gate_reason`) are carried into the audit. `trajectory_adapter_ok` and
`trajectory_source` are required for a positive comparison, and must point to
the validated C4′ manifest/adapter run rather than a hand-entered assertion.
An explicit
`straight_control_ok=false` is classified as
`tube_model_limitation_gate_failure`; the associated raw-control diagnostics
are retained rather than silently treated as a biological signal. A positive
result is impossible unless every matched construct passes all three primary
gates and the held-out bootstrap lower bound for `SHT − baseline` is above
zero.

The C4' trajectory adapter is independent of this sequence benchmark. It
accepts only matched multi-model mmCIF C4' coordinates and explicitly rejects
phosphate/bead-only trajectories, and matches canonical residue/base identity
as well as chain/order keys across models; no coarse-grained coordinate is
relabeled as C4'. The trajectory-source audit is recorded in
`results/external-trajectory-source-audit.csv`. In addition to the rejected
Matek oxDNA source, it now records three York all-atom candidates: a 2.09-GB
plectoneme archive, an AMBER linear-supercoil archive with fixed sequence,
σ, and force conditions, and a 480-MB IHF minicircle archive. The repository
downloads are currently blocked or otherwise unverified for C4′ content, so
coordinate format and C4' invariance remain unverified
(`results/external-trajectory-candidate-audit.md`). Two public
Zenodo oxDNA archives are also recorded there. They contain actual
supercoiling trajectories, but their nucleotide-site coordinates are not
atom-labelled C4′ records; the current adapter rejects them. They remain
future targets only for a separately validated coarse-grained adapter.
The same audit now records a 480-MB York IHF minicircle atomistic archive
(`ΔLk=-2…+3`, fixed 336-bp sequence); it is a promising protein/bending
control but remains blocked until its C4′ topology files pass the adapter.

For a future trajectory handoff, use
`results/external-trajectory-manifest.template.csv` and run
`python3 scripts/trajectory_manifest.py --input <manifest.csv>` first. This
metadata gate checks the full A/C/G/T sequence and SHA-256, explicit C4' atom
identity, linking number or superhelical density, force, condition, source,
and coordinate-file existence. It does not replace the Rust mmCIF adapter.

The local `DiscoveryMode/trajectory_points.csv` candidate was audited and
rejected because it contains only PC1/PC2 point-cloud coordinates, not C4′
atoms or fixed-condition metadata (`results/discoverymode-trajectory-audit.md`).

The deposited straight-DNA control panel (`1BNA`, `102D`, `111D`) is recorded
in `results/straight-control-panel/straight-control-panel.md`. PCA gives the
expected two-thread control in all cases; raw Theorem-5 anisotropy repeatedly
creates K≥3/apex artifacts. This is a model-validity diagnostic, not an
experimental plectoneme label, and it must be represented by the optional
`straight_control_ok` gate before any SHT-vs-sequence comparison is accepted.

