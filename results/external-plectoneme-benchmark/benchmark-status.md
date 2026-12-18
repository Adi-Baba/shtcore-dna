# External plectoneme benchmark

- verdict: **blocked_raw_labels_unavailable**
- validated rows: 0
- detail: The public article API/XML and the directly fetched version-1 supplement archive (10,596,136 bytes; SHA-256 `df1160e7f752f6b5efec4ee656b3cbbbd636ef2957eb9597e9dd48f0796c6115`) expose parameters, sequences, rendered figures, captions, and construction materials but no machine-readable measured-density table, per-molecule trace, or C4' coordinate. The transparent-reporting form says no source data were deposited, with reported data available from corresponding authors upon request. No numeric labels were present in this checkout and no figure digitization was used. The trajectory audit rejects the public oxDNA archives because they contain coarse-grained nucleotide sites rather than atom-labelled C4' coordinates; three York all-atom candidates are also recorded, but their archives are inaccessible or otherwise unverified for C4' content. No measurements or positive result were fabricated.

- source audit: `results/external-plectoneme-source-audit.csv`
- trajectory audit: `results/external-trajectory-source-audit.csv`

A valid comparison also requires an explicitly named relaxed/nicked control class and validated trajectory provenance (`trajectory_adapter_ok=true` plus a non-empty source) for every construct. A positive SHT verdict requires a held-out sequence split, passing refinement/mirror/axis-stability gates, and a bootstrap CI for `SHT − intrinsic-curvature baseline` whose lower bound is above zero. An explicit failed convention-sign audit is reported as `falsified_geometric_convention`; an explicit failed straight-DNA control audit is reported as `tube_model_limitation_gate_failure`.
