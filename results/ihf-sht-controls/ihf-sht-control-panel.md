# Atomistic protein-bent DNA SHT control panel

Run date: 2026-11-19.  This is a **static-structure geometry sanity panel**,
not a supercoiling trajectory benchmark and not a protein-binding prediction.
All rows use the paper tube-section implementation, PCA axis, 0.5 Å raster,
and ambiguity-preserving contour mapping.  Raw component, lineage, slice, and
apex files are kept beside each structure.

| entry | role / chains | max K | mean K | K≥3 fraction | births / deaths | merges / splits | contour apex window(s) |
|---|---|---:|---:|---:|---:|---:|---|
| 1IHF | IHF-bound duplex, auth C,D | 5 | 2.4375 | 0.5000 | 5 / 4 | 4 / 2 | strand 0: 23–31; strand 1: 0–6 |
| 5J0N | IHF/integrase-bound long duplex, auth A,B | 17 | 5.8125 | 0.9688 | 7 / 12 | 21 / 24 | strand 0: 3–172; strand 1: 113–137 |
| 5J0O | protein-bent short-DNA control, auth T,P | 4 | 1.5000 | 0.0625 | 5 / 5 | 0 / 0 | strand 0: 9–14; strand 1: 2–2 |

Interpretation is deliberately narrow.  The panel proves that real atomistic
protein-bound coordinates reach the SHT contour/lineage code and that the
multi-valued residue windows are emitted.  It does **not** establish biological
superhelical writhe: `ΔWr` is not identifiable without a matched straight
control with the same sequence, endpoints, and validated C4′ provenance.

The large 5J0N signal is a diagnostic stress case (long complex, many raw
section components, `K_max=17`), not evidence of a plectoneme.  5J0O is not a
duplex supercoil; it is retained only as a protein-bending negative-control
class.  No trajectory, sequence-energy, or causal claim is made from these
three static models.

## Files

- `1IHF/{slices,components,lineage-nodes,lineage-edges,lineage-events,contour-slices,apex}.csv`
- `5J0N/{slices,components,lineage-nodes,lineage-edges,lineage-events,contour-slices,apex}.csv`
- `5J0O/{slices,components,lineage-nodes,lineage-edges,lineage-events,contour-slices,apex}.csv`
- aggregate: `ihf-sht-control-summary.csv`
- audit: `python3 scripts/validate_ihf_controls.py`

Next gate remains external matched fixed-sequence/fixed-linking-number C4′
trajectories plus the published 250-bp plectoneme labels.  Until both arrive,
the external verdict stays `blocked_raw_labels_unavailable` /
`inconclusive_missing_trajectory_adapter`.
