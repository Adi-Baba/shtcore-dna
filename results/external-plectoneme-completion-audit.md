# Sequence-vs-supercoiling completion audit

Audit date: 2026-11-19. This is a requirement audit, not a biological result.

| Requirement | Current state | Evidence | What is still needed |
|---|---|---|---|
| Published 250-bp labels with sequence identity, controls, and replicates | **data-blocked** | `external-plectoneme-source-audit.csv`, `external-plectoneme-supporting-file-audit.md`, `external-plectoneme-benchmark/benchmark-status.md`, label template | Author-supplied numeric density table |
| Intrinsic-curvature/sequence baseline | **complete** | `src/sht/plectoneme.rs`, `results/external-plectoneme-curvature.csv`, `external-plectoneme-model-port.md` | None for the model-only baseline |
| Ambiguity-preserving contour assignment | **complete** | `src/sht/contour_slice_assignment.rs`, `scripts/contour_score.py`, hard-structure contour CSVs | No external labels yet for benchmark join |
| Multi-valued contour-to-bin score audit | **complete** | `sht-score-pca-32-audit.csv`, contour adapter tests | None in the adapter contract |
| Mixed/wrapped sequence-energy join | **complete as a branch-aware join** | `src/sht/sequence.rs`, `results/sequence-branch-audit/sequence-sht-slice-branches.csv`, branch regression test | External labels are still required for any biological comparison |
| Matched fixed-sequence C4′ trajectory validation | **adapter complete; data pending** | `src/io/trajectory.rs`, base-identity/order tests, `scripts/trajectory_manifest.py`, candidate audit | Actual fixed-Lk/fixed-force C4′ files; York plectoneme, AMBER, and IHF atomistic archives remain inaccessible/unchecked. Two downloadable oxDNA archives are explicitly rejected because they lack atom-labelled C4′ coordinates. |
| Refinement/mirror/axis/trajectory gates and uncertainty | **complete as evaluator** | `scripts/plectoneme_benchmark.py`, gate template, bootstrap tests | Supplied SHT scores, validated adapter provenance, and gate rows |
| Real SHT-vs-baseline comparison | **data-blocked** | blocked benchmark metrics/status; `results/hard-superhelical-sequence/curvature-join-audit.md` documents short-fragment rejection | Full-length labels, matched trajectories, and joined scores |
| Predeclared verdict | **implemented, not executable on absent data** | benchmark evaluator and status contract | Run once the two external inputs exist |
| Deposited straight-DNA control | **complete** | `results/discoverymode-control/1BNA-contour-control.md`; expanded panel in `results/straight-control-panel/straight-control-panel.md` and summary CSV | No benchmark labels are inferred from this control |

## Verification run

The current checkout passes the Rust library/binary/fixture suite, Clippy, and
format checks. The focused Python suites pass 33 tests (6 trajectory metadata,
5 contour mapping, 2 mapping construction, 1 metadata-schema, and 17 benchmark
evaluation). The
blocked run writes
an explicit `blocked_raw_labels_unavailable` metrics row, so no stale positive
or negative comparison survives an unavailable-data run.

The paper's public figures page exposes rendered figures and five DOCX
supporting files, not a machine-readable per-bin table. A direct fetch of the
listed version-1 ZIP was completed and inspected: its 11 PDF/DOCX/video
members contain plots/captions, parameters, sequences, and materials, but no
numeric density rows, per-molecule traces, or C4′ coordinates. The downloaded
transparent-reporting form explicitly states that no source data were
deposited; the version-of-record PDF points to the manuscript/supporting files
and directs reported-data access to the corresponding authors upon request.
File hashes and inspection results are recorded in
`external-plectoneme-supporting-file-audit.md`; the archive and version-record
rechecks, including the version-1 figures-page archive index and the separate
GEO genome-wide supercoil map audit, are recorded in
`external-plectoneme-source-audit.csv`.

The separate GEO context audit (`results/external-supercoil-context-audit.md`)
adds biological sequence-supercoiling context but deliberately does not count
as the missing plectoneme-density/C4′ benchmark input.

The York plectoneme, AMBER, and IHF archive URLs were directly re-probed on
2026-11-19; all three returned HTTP 403/Cloudflare HTML challenges. This
confirms the trajectory blocker is access-state, not an unperformed adapter
run. No archive bytes were routed into SHT.
