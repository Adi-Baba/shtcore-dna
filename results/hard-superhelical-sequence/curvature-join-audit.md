# Hard-structure curvature join audit

Audit date: 2026-11-19. This is a model-input compatibility audit, not a
biological comparison.

The published intrinsic-curvature implementation requires
`window_max_bp + tangent_span_bp` residues. Default paper settings are
40–120-bp windows and a 10-bp tangent span, so each sequence needs at least
130 bp. The four hard superhelical CIF entries contain only 12–27 residues per
selected strand. All eight strand inputs therefore fail closed before baseline
scoring; shortening the windows would no longer be the published model.

Consequences:

- existing contour/SHT apex outputs remain structural smoke data only;
- no curvature minimum is imputed from a short fragment;
- no SHT-vs-curvature claim is made for 8SZW, 8T02, 8T00, or 1ZYF;
- a full-length sequence/trajectory control remains required for the external
  250-bp benchmark.

The per-strand counts and exact gate are recorded in
`curvature-join-audit.csv`. The Rust command independently reports, for
example, `sequence length 27 is shorter than required 130 bp` for 8SZW:F.
