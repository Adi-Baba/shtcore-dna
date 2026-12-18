# Data request needed to close the external benchmark

Sources: <https://pmc.ncbi.nlm.nih.gov/articles/PMC6301789/> and the
article's [figures/additional-files page](https://elifesciences.org/articles/36557/figures).
The public additional files contain model parameters and insert sequences,
not the measured density table. The transparent-reporting form also states
that no source data were deposited; the file-level audit is recorded in
`results/external-plectoneme-supporting-file-audit.md`.

The public paper and analysis/model repositories provide the construct design,
parameter table, rendered figures, and analysis code. The machine-readable
eLife API/XML audit finds no numeric plectoneme-density attachment or embedded
table; the article's data-availability statement points to the manuscript and
supporting files, while the earlier PMC text says measured data are available
from the corresponding authors upon request. The current checkout therefore
contains no numeric experimental labels. The checked sources are recorded in
`results/external-plectoneme-source-audit.csv`.
The legacy v1 supplementary ZIP was also checked; it contains rendered PDF
plots and documents, not a numeric density table.
The version-of-record PDF likewise points to the manuscript/supporting files
and says the reported data are available from the corresponding authors upon
request; it does not add a machine-readable label attachment.

Request the following machine-readable table from the authors:

The header-only template is checked in at
`results/external-plectoneme-labels.template.csv`.

```text
construct_id,sequence,bin_start_bp,bin_end_bp,plectoneme_density,
measurement_sd,replicate_count,control_class,source,source_figure
```

`control_class` should distinguish relaxed/nicked controls, sequence inserts,
mutation/shuffle controls, and ordinary constructs. `plectoneme_density` must
remain the paper's relative 250-bp-bin density (not a digitized pixel value).
`sequence` must cover the full DNA coordinate axis used by the bins; if only an
insert sequence is available, provide the full template sequence plus the
validated insert offset rather than silently treating the insert as the whole
construct.
The repository importer and held-out/bootstrap verdict will run unchanged once
that CSV is supplied.

For the geometry side, supply a second construct-level gate table alongside
the SHT score table:

```text
construct_id,refinement_ok,mirror_ok,axis_stability_ok,convention_sign_ok,straight_control_ok,trajectory_adapter_ok,trajectory_source,axis_choice,
refinement_delta,mirror_error,axis_stability_delta,straight_control_max_k,
straight_control_multipass_fraction,straight_control_resolution_delta,gate_reason
```

`construct_id`, the three structural gate booleans, `trajectory_adapter_ok`,
and `trajectory_source` are required for any comparison; `convention_sign_ok`
is optional but must be supplied when a signed convention audit was run. The
diagnostics document how the gates were obtained; a missing or failed required
gate cannot be omitted from the analysis. An explicit false convention sign is
classified as a falsification, not silently dropped.
`results/external-plectoneme-gates.template.csv` is the checked-in header
template. `straight_control_ok` is optional at intake but must be present for
any analysis claiming raw-axis multipass; if false, the evaluator returns
`tube_model_limitation_gate_failure`. The matching score-table header is
`results/external-plectoneme-sht.template.csv`.
`trajectory_adapter_ok` and `trajectory_source` are required for any SHT
comparison; they must identify a validated C4′ adapter/manifest run. Missing
or false values return `inconclusive_missing_trajectory_adapter`.
If the matched trajectories are simulation snapshots, provide actual C4'
coordinates with fixed sequence, linking number, and force metadata. The
adapter rejects bead/phosphate-only coordinates rather than relabeling them.
Use the checked-in metadata template
`results/external-trajectory-manifest.template.csv` and validate it with
`python3 scripts/trajectory_manifest.py --input <manifest.csv>` before the
Rust C4' adapter. This metadata check does not substitute for coordinate
validation.

