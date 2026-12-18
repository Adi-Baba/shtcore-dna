# Evidence-backed SHT default freeze

This is the post-audit default decision. It records observed convergence; it
does not use the unresolved open-curve writhe sign to tune the tube model.

## Frozen production settings

| Setting | Frozen value | Evidence |
| --- | ---: | --- |
| Height axis | `Pca` | The ten-core panel has zero coarse/fine PCA-axis angle drift; raw Theorem-5 search remains an explicit experimental mode because fixture axes can be oblique and expensive. |
| Raster cell size | `0.125 Å` | The 1,008-entry convergence study and fine-grid sample support the existing resolution; the 0.125→0.0625 Å sample stayed within the empirical area/centroid/moment/twist envelopes except one component-count mismatch. |
| Tube radius | `1.0 Å` | Existing paper-tube geometry setting; no independent biological calibration was introduced in this gate. |
| Raster allocation cap | `2,000,000` cells | Required by the observed 7PEV fine-grid allocation, with headroom. |
| Area gate | `2%` relative | Empirical 0.125→0.0625 Å envelope. |
| Centroid gate | `0.10 Å` | Empirical fine-grid envelope. |
| Normalized moment gate | `5 Å²` | Empirical fine-grid envelope. |
| Twist/axis-winding gates | `0.001 turns` each | Empirical fine-grid envelopes. |
| Component identity | Required identical `K(h)` | A topology mismatch is scientifically meaningful and is not hidden by numeric tolerances. |

The expanded ten-core run independently confirms the topological signal is
not a raster-resolution artifact: coarse and fine multipass fractions are
`1.000000` for every entry, with fine mean `K=6.041667…6.208333` and zero
reported PCA-axis angle drift. These observations do not justify changing a
default, especially while the separate writhe closure gate is unresolved.

The final open-writhe and closure diagnostics remain in their own estimands;
no writhe threshold, axis choice, or tube acceptance default is changed by
their sign disagreement.
