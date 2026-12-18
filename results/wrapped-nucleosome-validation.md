# Real wrapped-DNA validation: expanded gated run

Run: 2026-11-18. Ten local nucleosome structures were selected from the
hard-dataset coordinates, with their deposited DNA chain pairs. Each was
analysed with the paper tube-section model at 0.25 Å and 0.125 Å raster cells,
48 slices, and the same lineage settings. The differential-writhe module is
new code; it does not restore the retired axis-centroid proxy. The straight
control axis is explicitly oriented along deposited residue progression so an
unoriented PCA sign cannot manufacture an opposite-handed control.

## Observed tube geometry

| entry | chains | coarse multipass | fine multipass | control multipass (fine) | fine mean K | control mean K | fine max K | births | deaths | merges | splits | PCA axis drift |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1AOI | A,B | 1.000 | 1.000 | 0.000 | 6.167 | 2.000 | 8 | 41 | 41 | 2 | 2 | 0.00° |
| 1KX3 | A,B | 1.000 | 1.000 | 0.000 | 6.125 | 2.000 | 7 | 43 | 39 | 4 | 2 | 0.00° |
| 3AN2 | I,J | 1.000 | 1.000 | 0.000 | 6.167 | 2.000 | 7 | 36 | 29 | 5 | 1 | 0.00° |
| 2PYO | A,B | 1.000 | 1.000 | 0.000 | 6.083 | 2.000 | 7 | 39 | 43 | 0 | 2 | 0.00° |
| 1KX5 | A,B | 1.000 | 1.000 | 0.000 | 6.083 | 2.000 | 7 | 41 | 43 | 0 | 1 | 0.00° |
| 1F66 | A,B | 1.000 | 1.000 | 0.000 | 6.042 | 2.000 | 7 | 43 | 45 | 0 | 1 | 0.00° |
| 1KX4 | A,B | 1.000 | 1.000 | 0.000 | 6.167 | 2.000 | 8 | 40 | 42 | 6 | 7 | 0.00° |
| 1P34 | A,B | 1.000 | 1.000 | 0.000 | 6.208 | 2.000 | 8 | 42 | 40 | 1 | 0 | 0.00° |
| 1P3B | A,B | 1.000 | 1.000 | 0.000 | 6.167 | 2.000 | 8 | 43 | 41 | 2 | 1 | 0.00° |
| 5GSU | I,J | 1.000 | 1.000 | 0.000 | 6.167 | 2.000 | 8 | 40 | 42 | 0 | 1 | 0.00° |

This is a positive geometry result: real nucleosome DNA is not a two-thread
cross-section problem. Every interior slice contains at least three actual
tube components, with mean `K` between 6.04 and 6.21 (maximum 7–8), while the
matched controls remain exactly two-thread (`K = 2`). The lineage graph sees
explicit births/deaths plus merges/splits rather than silently collapsing
those passes. PCA's height axis is stable between the two tested raster
scales.

## Differential-writhe gate

The matched straight controls preserve residue count, median radius, median
rise, and nominal B-DNA local phase (10.5 bp/turn, with the observed strand
handedness). Their tube sections remain exactly two-component controls at both
resolutions. Edge-vector writhe is the polygonal solid-angle calculation;
Simpson is an independent double quadrature (64 panels per edge pair, with a
32-panel refinement check). Values below are turns; `Δ = wrapped − control`.

| entry | edge Δ | Simpson Δ | edge–Simpson | Simpson refinement | mirror error |
|---|---:|---:|---:|---:|---:|
| 1AOI | 0.5709 | 0.5709 | 0.0000 | 0.0000 | 0.0000 |
| 1KX3 | 0.6514 | 0.6514 | 0.0000 | 0.0000 | 0.0000 |
| 3AN2 | 0.4301 | 0.4301 | 0.0000 | 0.0000 | 0.0000 |
| 2PYO | 0.6121 | 0.6121 | 0.0000 | 0.0000 | 0.0000 |
| 1KX5 | 0.6165 | 0.6165 | 0.0000 | 0.0000 | 0.0000 |
| 1F66 | 0.6233 | 0.6233 | 0.0000 | 0.0000 | 0.0000 |
| 1KX4 | 0.7688 | 0.7688 | 0.0000 | 0.0000 | 0.0000 |
| 1P34 | 0.6395 | 0.6395 | 0.0000 | 0.0000 | 0.0000 |
| 1P3B | 0.6701 | 0.6701 | 0.0000 | 0.0000 | 0.0000 |
| 5GSU | 0.5025 | 0.5025 | 0.0000 | 0.0000 | 0.0000 |

Mirror antisymmetry, edge/Simpson agreement, and refinement all pass. Ten
converged deltas are all positive, range 0.430–0.769 turns, and have a nominal
one-sided sign probability `1/1024` under the prespecified negative-sign
expectation (the structures are not assumed independent). No near-singular
fallback pairs were needed in this regenerated run, so no close-edge
contribution was dropped or substituted.

## Uncertainty output

`results/wrapped-nucleosome-uncertainty.csv` reports deterministic bootstrap
intervals (5,000 resamples, seed `20261116`). The aggregate mean of the ten
full-structure `ΔWr` values is `0.6085` turns with a structure-level 95%
interval `[0.5536, 0.6608]`. Per-entry `ΔWr` intervals are computed from
contiguous residue windows; the file keeps the full-structure point estimate
and the window estimand separate because open-curve end effects make them
different quantities. Slice bootstrap intervals are included for multipass
fraction, mean/max `K`, and lineage-event rates. Axis-drift intervals are
computed from residue-window PCA axes; they span roughly `6.6–71.8°`
across entries, while the separate coarse/fine resolution drift is exactly
`0°` for every structure.
Homotopy-indicatrix CIs use the branch-preserving residue-edge decomposition:
the full 40-step homotopy selects one integer branch, the geodesic closure
term is distributed across local spherical-area terms, and those terms are
bootstrapped without independently reselecting branches on truncated curves.
This keeps the homotopy interval on the same topology branch as its point
estimate. The resulting per-entry intervals are broad and cross zero
(approximately `−3.9…+3.0` turns), so residue-scale homotopy writhe is not
individually converged even though the structure-level aggregate remains
negative in the convention summary.
The same file now includes a separate 50%-chain overlapping-block interval.
It preserves the full-chain branch and endpoint-closure share while accounting
for adjacent-edge correlation; its observed span narrows to about
`−3.9…+1.5` turns, but still crosses zero for all ten entries.  This rejects
the independence artifact as the sole explanation, while keeping homotopy
writhe sign-gated and leaving production defaults frozen.

The runner also writes `results/wrapped-nucleosome-control-sensitivity.csv`.
Replacing the frozen nominal 10.5-bp control phase with the observed projected
phase makes the control writhe collapse toward zero and produces `ΔWr≈2.85–4.92`
turns, far from the independently constructed centerline (`0.52–0.95` turns).
This sensitivity confirms that the observed phase contains the superhelical
axis rotation and must not be reused as a straight-control local phase. The
nominal B-DNA control remains the primary, conservative matched control.

`results/wrapped-nucleosome-orientation.csv` now also records an independent
signed centreline-pitch slope. Nine of ten deposited structures are
negative-pitch under a PCA axis oriented along residue progression; the lone
near-zero exception is 3AN2. This agrees with the paper-faithful analytic
negative-pitch fixture and rules out treating the real panel as a globally
mirrored coordinate frame.

`results/wrapped-nucleosome-closure-sensitivity.csv` records a separate
endpoint diagnostic. Closing each open strand with a direct final-to-first
edge yields closed differential values of `9.125–26.987` turns, compared with
`0.430–0.769` turns for the primary open estimator; the closed control writhe
is itself large (`−4.22` to `−22.11` turns). This confirms that direct polygon
closure is dominated by the arbitrary endpoint bridge and cannot determine
the physical nucleosome sign. It is retained as a reproducible sensitivity
result only; no primary estimator or default was changed.

The same file includes tangent-extension closure. Extending both endpoints
along their local strand tangents gives negative differential values for all
ten structures at 1×, 2×, and 4× the wrapped contour length: mean `−0.1631`,
`−0.2394`, and `−0.2868` turns respectively (no positive entries at any
scale). This sign is robust and agrees with the expected left-handed wrap,
but the closure path is still a diagnostic until the paper-faithful
entry/exit convention is explicitly selected and its magnitude is refined.

The closure CSV also records the geodesic tangent-indicatrix estimator. With
the residue-oriented centreline direction as its reference, strand-level
differentials are `−4.036` to `−4.460` turns because the straight controls
retain a `+3.64` to `+4.49` local-helical branch contribution. The analogous
centreline indicatrix values are near zero (`−0.204` to `+0.085`), unlike the
positive spatial centerline edge values. This branch/reference mismatch is
explicitly retained as an audit finding and is not used for the verdict.
The same closure CSV now includes tangent extension on the reconstructed
centreline. Its 1×/2×/4× differentials span roughly `−11.4` to `+8.7` turns
across the panel, with no stable sign or scale. This axis closure is rejected;
the paper-axis object still requires a structure-preserving entry/exit rule.
`results/wrapped-nucleosome-indicatrix-branches.csv` exposes the branch
candidates; adding the `k=+2` branch gives `−0.460` to `−0.036` turns and
matches the tangent-extension sign, but no branch is selected yet.
The independent 40-step control-to-wrapped homotopy now selects `k=+2` for
all ten entries, yielding continuous values `−0.460` to `−0.036` turns; its
largest step jump is `0.462` turns. This is the current candidate for a
paper-compatible open-curve branch, but it remains separate from the frozen
primary estimator until the homotopy path is further validated.
The branch and final value are unchanged at 20/40/80 homotopy steps. The
structure-level convention summary gives 95% CIs of `[0.5536,0.6608]` for
the frozen open estimator, `[−0.2800,−0.2009]` for tangent extension, and
`[-0.3975,-0.2659]` for the 40-step homotopy-indicatrix estimator.
Linear, quadratic, and smooth-step homotopies agree exactly for every
structure, with `k=+2` throughout (`results/wrapped-nucleosome-indicatrix-path-sensitivity.csv`).

## Predeclared verdict status

**Tube geometry:** positive multipass/lineage result across all ten structures.

**Superhelical writhe:** **WRONG-SIGN VERDICT** under the frozen protocol.
`ΔWr` is converged and consistently positive, not negative. Per the
predeclared rule, this falsifies the current geometric sign convention; it is
not evidence that nucleosomes lack superhelical writhe. The remaining audit is
the external PDB-to-paper handedness map; no sign flip or threshold change is
being applied.

Raw rows: `results/wrapped-nucleosome-validation.csv`.

The separate 7XX6 linker audit qualifies this verdict: its 147-bp core changes
from negative to positive `ΔWr` when the straight-control slope is continuously
moved from nominal 10.5-bp phase to observed projected phase, with a smooth
zero crossing near fraction 0.5.  Thus the wrong-sign result is a verdict for
the frozen nominal-control estimand, not a universal sign claim; closure and
control reference remain unresolved for biological interpretation.
The ten-core coordinate-morph audit shows no analogous transition: all ten
entries remain positive from nominal through observed control geometry
(`results/wrapped-nucleosome-control-morph.csv`).  The 7XX6 sensitivity is
therefore structure/endpoint-specific rather than a panel-wide control bug.

The reconstructed-centreline homotopy is the required axis-level check:
`results/wrapped-nucleosome-centerline-homotopy.csv` gives a ten-structure mean
of `−0.000750` turns (95% CI `[−0.063510,0.049814]`), with every per-entry
50%-block interval crossing zero.  Applying the predeclared verdict rule, the
axis result is mixed/unstable and therefore indicates a tube/closure limitation;
it does not support real superhelical writhe despite the strand-level negative
homotopy aggregate.

The endpoint-conditioned geodesic tangent-loop audit is also converged: its
centreline mean is `−0.075118` turns (95% CI `[−0.632811,0.344868]`) at every
4/8/16/32 subdivision level. Its strand differential remains branch/control
dominated (`−8.07…20.19` turns), so this independent closure does not resolve
the physical sign and is retained as a rejection diagnostic.

Overlapping 50%-chain windows under the same endpoint-conditioned closure give
mean `−0.175244` turns (95% CI `[−0.515914,0.151418]`); most per-entry
intervals cross zero and several structures change materially with the window.
This independent structure-preserving uncertainty check confirms that the
near-zero axis result is not cured by changing the resampling unit.

The orientation export independently fixes the coordinate handedness: every
deposited duplex has a positive local phase slope (`0.021734…0.057505` turns per
residue), while 9/10 centreline pitches are negative and the remaining 3AN2
pitch is effectively zero.  Thus the paper's positive-twist/negative-pitch
convention is compatible with the deposited coordinates; only the physical
control/closure estimand remains unresolved.

The parallel-transport control provides an additional control-estimand audit:
its local slopes are `0.0841…0.0924` turns/residue and its open differential
has mean `+1.326217` (95% CI `[1.123543,1.499466]`). The positive sign therefore
survives removal of centreline bending from the phase reference. The associated
centreline closure remains unstable (`+0.062389`, CI `[−4.807035,4.734935]`),
so this is a control-sensitivity finding, not biological writhe support.

The paper-faithful SHT projected axis-winding differential is independently
negative for all ten structures, with mean `−0.074718` turns (95% CI
`[−0.139551,−0.037440]`). This is the expected positive result for the paper’s
left-handed superhelical winding observable. It is explicitly kept separate
from full Gauss writhe because the latter requires a physical open-curve
closure that this panel does not identify.
