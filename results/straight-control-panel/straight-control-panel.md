# Straight-DNA control panel

This panel applies the same contour-aware tube-section CLI to three deposited
two-strand duplexes (`1BNA`, `102D`, `111D`) at 32×0.50 Å and 64×0.25 Å,
using both the PCA axis and the raw Theorem-5 anisotropy axis. It is a
geometric acceptance audit, not a plectoneme-density benchmark.

## Result

The PCA axis is reproducible across all three controls: `max K=2`, zero
`K≥3` multipass fraction, and no apex windows at either resolution. The raw
anisotropy axis fails the same straight-DNA sanity check in every structure:

- `1BNA`: `max K=3`, multipass fraction `0.03125`, 1→2 apex windows;
- `102D`: `max K=5`, multipass fraction `0.84375`, 2 apex windows at both
  resolutions;
- `111D`: `max K=5` at both resolutions, multipass fraction `0.0625→0.078125`,
  and 1→3 apex windows.

The raw-axis false positives are therefore not a one-structure accident. They
are a systematic axis/control failure for these straight duplexes. No axis
default, tube threshold, or biological interpretation is changed here; the
benchmark gate must reject a supplied analysis when this control audit is
false. Full numeric rows are in `straight-control-summary.csv`; per-slice
exports are in each structure subdirectory (the existing 1BNA exports remain
under `results/discoverymode-control/`).
