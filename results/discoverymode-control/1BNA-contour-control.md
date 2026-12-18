# 1BNA straight-DNA contour control

`1BNA.cif` is a deposited two-strand C4′ duplex and was processed through the
same contour-aware paper-tube CLI used for the hard structures. This is a
control audit, not an experimental plectoneme label or a writhe result.

| Axis | Grid | max `K(h)` | multipass fraction (`K≥3`) | apex windows |
|---|---:|---:|---:|---:|
| PCA | 32 × 0.50 Å | 2 | 0 | 0 |
| PCA | 64 × 0.25 Å | 2 | 0 | 0 |
| raw Theorem-5 | 32 × 0.50 Å | 3 | 0.03125 | 1 |
| raw Theorem-5 | 64 × 0.25 Å | 3 | 0.03125 | 2 |

The PCA control behaves as expected for a straight duplex: two components,
no multipass apex, and stable zero multipass fraction under refinement. The
raw Theorem-5 axis produces a small but persistent `K=3` artifact and shifts
the apex windows between resolutions. This is evidence that raw-axis output
requires a straight-control acceptance/convergence gate; it is not evidence of
supercoiling in 1BNA. No axis default or threshold is changed here.

The full numeric summary is `1BNA-contour-summary.csv`; the slice/apex exports
are in this directory.
