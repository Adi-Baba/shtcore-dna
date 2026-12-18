# Published intrinsic-curvature model port

The checked-in profiles were regenerated on 2026-11-18 with
`curvature-baseline --parameter-sd-fraction 0.05`. The fraction is a declared
relative sensitivity envelope, not a confidence interval; the published
parameter table does not provide a covariance estimate.

The implementation follows the public `PlectonemeCode.ipf` equations:

- ordered dinucleotide direction, twist, wedge, roll/tilt compliance;
- accumulated homogeneous transforms for the relaxed path and major-groove
  frame;
- endpoint tangent angle `asin(|t_plus × t_minus|)` over 40, 48, …, 120 bp;
- centered compliance smoothing and the eight terms `Z1`–`Z7`;
- log-sum-exp accumulation across windows, followed by the relative score
  normalization in `curvature_to_bins.py`.

The source listing writes homogeneous coordinates in an Igor row-wave
convention. The Rust implementation uses the equivalent column-vector form;
`published_transform_advances_the_relaxed_path` guards against accidentally
transposing the transform in a way that collapses a straight path to the
origin. Finite-handle effects are available through `apply_end_effects` but
remain disabled by default for insert-only sequence rows. The CLI exposes this
as `--apply-end-effects` with explicit handle and average-plectoneme-length
arguments.

This artifact is a sequence-only baseline. It is not an experimental density,
does not calibrate SHT, and does not alter the raw-label blocker recorded in
`external-plectoneme-benchmark/benchmark-status.md`.
