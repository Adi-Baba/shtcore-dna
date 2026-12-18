# Writhe orientation audit

Run: 2026-11-18.  This audit anchors the sign convention before any new
nucleosome threshold or default is changed.

## Frozen coordinate convention

The reference curve is sampled in increasing parameter order as

`r(t) = (cos t, sin t, 0.15 t)`.

Viewed from `+z`, the curve rotates counter-clockwise while advancing toward
`+z`; this is the right-handed reference for this crate and must produce
positive writhe.  Reflection `x -> -x` is the left-handed/mirrored reference
and must produce the equal negative value.  Traversal reversal is applied to
both members of a matched wrapped/control pair and must leave differential
writhe unchanged.

## Executed fixtures

The `sht::writhe` unit suite now includes:

- a 2.25-turn right-/left-handed helix with explicit positive/negative sign
  assertions;
- a 2.5-turn superhelix/plectoneme-like curve with the same mirror sign test;
- independent polygonal edge-vector and Simpson estimates for every signed
  fixture;
- exact mirror antisymmetry checks;
- consistent reversal of both matched chains, checking that `ΔWr` is
  orientation-order invariant;
- planar-circle zero-writhe and matched-control cancellation checks.

The edge and Simpson estimates agree within the fixture tolerances, and all
signed tests pass.  This establishes the mathematical convention used by the
implementation; it does not yet prove that deposited nucleosome chain labels
are physically oriented the way the frozen nucleosome expectation assumes.

## Paper-faithful analytic wrap

The analytic geometry audit found and fixed a real parameterisation error. The
old superhelix `handedness` sign reversed both azimuth and pitch, which only
traversed the same centreline backwards and therefore could not reverse its
writhe. `superhelix_with_local_handedness` now keeps residue progression fixed
and assigns handedness to pitch independently of local duplex twist.

The paper-faithful wrapped fixture uses positive local B-DNA twist and
negative superhelix pitch. At 65 samples its strand writhe is `+1.666` turns,
while its reconstructed midpoint-centreline writhe is `−0.469` turns; the
mirrored values are exactly `−1.666` and `+0.469`. A strand writhe value still
contains local helical winding, while the reconstructed axis carries the
negative toroidal-wrap sign.

This sign choice follows the nucleosome superhelix parameterisation in Bishop
et al., which uses positive DNA twist with negative torsion for the
left-handed nucleosome model: <https://pmc.ncbi.nlm.nih.gov/articles/PMC2479575/>.

## Next gate

Apply this convention to each deposited nucleosome chain: record chain order,
residue-direction audit, and both strand signs before rerunning the ten-case
panel.  A sign change is allowed only when independently justified by that
orientation record; no axis or acceptance threshold is changed here.

The hard dataset also contains 7XX6, a linker-histone assembly with matched
169-mer DNA chains (`I`/`S`). Its dedicated closure run is recorded in
`results/linker-closure-audit.md`: strand closure is negative while centreline
closure is positive and unstable. It is therefore retained as a separate
endpoint-regime control, not silently pooled into the ten-core statistics.

## Deposited-chain audit result

The regenerated runner writes `results/wrapped-nucleosome-orientation.csv`.
All ten selected structures chose the reversed partner for spatial pairing
(`B`/`J` against `A`/`I`), but both deposited strands had the **same positive
edge writhe sign**.  Their absolute strand-writhe differences were small
(0.0005–0.1001 turns), so the positive differential sign is not caused by
choosing one anomalous strand.  This narrows the remaining audit to the
geometric handedness convention of the deposited coordinate frame versus the
paper's left-handed nucleosome convention; it does not justify flipping the
data by hand.

The independently constructed midpoint centerlines are also positive
(`+0.5246` to `+0.9509` turns), so the sign is shared by both strands and the
duplex centerline.  The strands' larger absolute values (`+3.9588` to
`+5.0095` turns)
are the local helical contribution that differential subtraction is intended
to remove.  The remaining question is therefore the external physical
orientation convention, not residue sorting or strand selection.

The new independent centreline-pitch diagnostic changes that assessment. With
the PCA axis oriented along deposited residue progression and a right-handed
transverse frame, nine of ten structures have negative signed pitch slopes
(`−0.00081…−0.00117` turns/Å); only 3AN2 is near zero and slightly positive
(`+0.000096`). Thus the deposited centreline geometry is predominantly
negative-pitch in the paper sense even though its open Gauss writhe is
positive. This isolates the remaining issue to open-end/closure treatment,
not a global mirror of the PDB coordinates.

The TxT helical document defines the centroid-winding proxy with `atan2(Y, X)`
but does not specify a deposited-coordinate reflection or a 5'→3'
nucleosome viewing convention.  The paper text alone therefore cannot select
negative versus positive for these PDB/mmCIF coordinates.  The audit retains
both facts explicitly: the implementation's mathematical right-handed
reference is positive, while the frozen nucleosome expectation requires an
independently documented physical orientation map.

## Expanded panel and control-axis correction

The ten-structure rerun exposed and fixed a separate numerical issue: PCA
returns an unoriented line, and three structures initially received a
straight control with the opposite local helix sign, creating artificial
`ΔWr` values near `+9` turns. The control now orients its PCA axis along the
deposited residue progression. After that fix, all ten controls are stable
(`K=2`) and the ten differential values are `+0.430` to `+0.769` turns. This
is a control-construction correction, not a sign flip of the Gauss integral.

The external convention is documented separately: wwPDB coordinates use a
right-handed Cartesian system, while canonical nucleosomes are described as
left-handed toroidal wraps. The remaining mapping from those physical words
to the open-curve differential-Gauss sign must be stated explicitly before
the frozen negative-sign verdict is changed.

## Open-curve closure sensitivity

The runner now emits `results/wrapped-nucleosome-closure-sensitivity.csv`.
It applies a deliberately separate diagnostic: close each ordered strand by
the final-to-first polygon edge, then recompute the edge-vector writhe for the
wrapped and matched-control curves. This does **not** replace the primary
open-curve protocol. Across all ten entries, the primary open deltas are
`+0.430` to `+0.769` turns, while the artificial closed deltas are `+9.125`
to `+26.987` turns; the closed controls themselves contribute roughly
`−4.22` to `−22.11` turns. The spread tracks the unphysical endpoint bridge,
not a stable biological signal. Therefore direct polygon closure is rejected
as the physical convention, and a tangent/entry-exit closure (or another
independently justified open-curve convention) is still required before the
paper's expected sign can be mapped onto deposited coordinates.

The same CSV now includes a tangent-extension diagnostic. Each endpoint is
extended along its local strand tangent and the distant endpoints are joined;
the extension is evaluated at 1×, 2×, and 4× the wrapped contour length (the
runner's primary tangent columns use 2×).
All ten structures are negative at all three scales:

| tangent extension | mean ΔWr (turns) | range (turns) | positive entries |
|---|---:|---:|---:|
| 1× reference | −0.1631 | −0.2644…−0.0740 | 0/10 |
| 2× reference | −0.2394 | −0.3486…−0.1268 | 0/10 |
| 4× reference | −0.2868 | −0.4003…−0.0855 | 0/10 |

This is the first non-trivial sign result: the positive open-curve sign is
not invariant to a physically motivated endpoint treatment, while the
tangent-closure sign is robust across the declared scale range and agrees
with the paper's left-handed nucleosome expectation. It remains a diagnostic,
not yet the primary verdict, because the paper does not specify this exact
closure path and the magnitude is not yet converged to a closed-topology
target.

Applying the same tangent extension to the reconstructed centreline does not
solve the problem: its 1×/2×/4× differentials range from about `−11.4` to
`+8.7` turns across the ten structures. The axis closure is therefore
explicitly rejected as endpoint-dominated, even though strand tangent closure
has a stable negative sign.

## Geodesic tangent-indicatrix diagnostic

The implementation also includes a separate Fuller/Maggs-style estimator that
closes the tangent indicatrix by the shortest spherical geodesic, using an
explicit reference direction. This follows the open-curve construction in
Barbi, Mozziconacci, and Victor, *Phys. Rev. E* 71, 031910 (2005), rather
than inventing a spatial endpoint bridge. The ten strand-level differential
values with the residue-oriented centreline direction as reference are
negative (`−4.036` to `−4.460` turns), but the matched straight controls
contribute `+3.64` to `+4.49` turns. The branch-sized offset is therefore a
local-helical/indicatrix branch effect, not a validated superhelical writhe
estimate. Applying the same indicatrix diagnostic to the duplex centreline
gives values near zero (`−0.204` to `+0.085`), while the spatial edge
centerline values remain positive (`+0.525` to `+0.951`). These discrepancies
are retained as evidence that reference/branch selection must be resolved;
the indicatrix estimator is not promoted to the primary result.

To prevent hidden modulo choices, the runner also writes
`results/wrapped-nucleosome-indicatrix-branches.csv`, listing raw
`ΔWr + 2k` candidates for `k = −2…+2`. The `k=+2` candidate is negative for
all ten structures (`−0.460` to `−0.036` turns) and lies near the independent
tangent-extension values (`−0.349` to `−0.127` at 2×). This agreement is
useful evidence, but not a license to select that branch: the required next
step is an independent continuous homotopy from the straight control to each
wrapped geometry, which would fix the branch without using the expected
biological sign.

The branch is now resolved by an independent continuity test. For each
structure, the wrapped strand is linearly interpolated from its matched
straight control in 40 steps, and the indicatrix differential is unwrapped
starting at exactly zero for the control. Every structure selects `k=+2`; the
continuous final values are `−0.460` to `−0.036` turns, with maximum
step-to-step jumps of `0.462` turns. This agrees in sign and scale with the
2× tangent-extension diagnostic without consulting the expected biological
sign. The result is now a reproducible candidate physical closure, although
the interpolation path itself must still be compared against a structure-
preserving homotopy before promotion to the primary estimator.

The homotopy-resolution check is stable: 20, 40, and 80 interpolation steps
select `k=+2` and produce identical final values for all ten structures. The
40-step structure-level bootstrap mean is `−0.3417` turns with 95% CI
`[−0.3975,−0.2659]`. For comparison, the 2× tangent-extension mean is
`−0.2394` (`[−0.2800,−0.2009]`), while the frozen open estimator remains
`+0.6085` (`[0.5536,0.6608]`). The sign disagreement is now attributable to
explicit closure estimands rather than numerical noise.

The path-shape audit is also stable. Linear, quadratic, and smooth-step
control-to-wrapped schedules produce identical final values and `k=+2` for
all ten structures (`results/wrapped-nucleosome-indicatrix-path-sensitivity.csv`).
This rules out the tested interpolation schedule as the source of the branch
choice, while leaving the physical interpretation of the homotopy to the
final closure-promotion gate.

The closed-curve reference gate now includes a 400-point `(2,3)` torus-knot
polygon. It returns `−3.51786` turns for the declared traversal, within
`0.003` turns of the independent `−3.51557` reference after aligning
orientation, and its reflected curve reverses sign to machine precision.
This validates the closed polygon estimator without conflating it with the
open nucleosome endpoint convention.

The uncertainty export now uses a topology-preserving residue-edge bootstrap
for the homotopy point. The full-structure integer branch is selected once;
local spherical-area terms, including a distributed geodesic-closure term, are
rescaled and bootstrapped without reselecting branches on truncated curves.
This supplies a homotopy CI on the same branch as the reported point.
Those residue-edge intervals are nevertheless broad and cross zero (about
`−3.9…+3.0` turns across the panel). Thus branch consistency is solved, but
residue-scale homotopy writhe is not yet converged; only the independent
structure-level aggregate has a stable negative CI.

To test whether the broad interval was an independence artifact, the runner
now also exports a declared 50%-chain overlapping-block estimator in
`results/wrapped-nucleosome-uncertainty.csv`.  Blocks keep the full-chain
branch and distributed endpoint closure fixed, scale their local area sum to
the full tangent count, and are recentered on the full-chain point estimate.
The block intervals narrow substantially (roughly `−3.9…+3.0` to
`−3.9…+1.0` turns across the panel), but still cross zero for every entry.
This is positive methodological progress—correlation is quantified rather
than hidden—but it does not license promotion of the homotopy estimator or a
default change.

The frozen ten-structure panel was also subjected to a coordinate-morph
control audit (`results/wrapped-nucleosome-control-morph.csv`).  Every entry
stays positive at all nominal→observed morph fractions; endpoint values span
`0.43…0.77` and `2.85…4.92` turns, with no zero crossings to bootstrap.
Therefore the smooth sign transition is specific to the linker-containing
7XX6 geometry, not a universal artifact of the ten-core panel.
At the morph midpoint, the independent Simpson cross-check agrees with the
edge-vector delta for all ten entries to the exported precision; the midpoint
deltas are `2.51…3.40` turns and every `edge_simpson_abs_diff` is `0.000000`
in `results/wrapped-nucleosome-control-morph-midpoint.csv`.

The centerline-level geodesic homotopy is now exported separately in
`results/wrapped-nucleosome-centerline-homotopy.csv`.  Its ten-structure mean
is `−0.000750` turns with 95% CI `[−0.063510,0.049814]`; every 50%-block CI
crosses zero.  Thus the strand-level negative homotopy aggregate is not
reproduced by the reconstructed duplex axis.  Under the predeclared rule this
is a mixed/unstable centerline result—evidence of a tube/closure limitation,
not support for real nucleosome superhelical writhe.

As an independent endpoint audit, `geodesic_differential_writhe` closes the
wrapped and control tangent indicatrices by shortest geodesics at exit and
entry, with no fixed spherical reference. The centreline result is identical
at 4, 8, 16, and 32 geodesic subdivisions: mean `−0.075118` turns, 95% CI
`[−0.632811,0.344868]`. Strand values span `−8.07…20.19` turns because the
local helical branch is not removed by this closure. The method is therefore
numerically converged but mixed/control-dominated, and is rejected as a
physical promotion (`wrapped-nucleosome-geodesic-closure-refinement.csv`).

A second structure-preserving check evaluates the same geodesic closure on
overlapping 50%-chain windows, without rescaling local values to the full
chain. The window mean is `−0.175244` turns with 95% CI
`[−0.515914,0.151418]`; most per-entry intervals cross zero, while 3AN2,
2PYO, 1KX5, and 1KX4 show strong endpoint-window sensitivity. This confirms
that the broad residue-edge interval is not an independence artifact and that
the physical closure gate remains unresolved
(`wrapped-nucleosome-geodesic-window.csv`).

The missing reference-direction choice was then audited independently.  The
new `wrapped-nucleosome-reference-sensitivity.csv` compares the old endpoint-
displacement reference with a residue-oriented PCA-axis reference.  The
wrapped-strand continuous homotopy values are identical for all ten entries;
only the integer branch label can change (a gauge shift).  Reconstructed
centreline values remain small and mixed (`−0.204…+0.085` turns).  The signed
analytic fixture reproduces this invariant continuous differential under
endpoint, axis, and transverse reference directions, while deliberately not
requiring branch-label equality.

The deposited-coordinate handedness is now independently pinned in
`wrapped-nucleosome-orientation.csv`: the local duplex phase slope is positive
for all ten entries (`0.021734…0.057505` turns per residue; mean `0.036352`),
while nine centreline pitches are negative.  The only exception, 3AN2, is
near zero (`+0.00009584` turns/Å), not a sign-reversed wrap.  This agrees with
the paper fixture convention (positive local twist, negative superhelix
pitch), so a global coordinate reflection is ruled out.  The remaining sign
ambiguity is therefore the matched-control/entry-exit closure estimand, not
the deposited coordinate handedness.

To remove centreline bending from the control phase, the runner now
parallel-transports a transverse frame along each reconstructed centreline and
uses that local phase slope to build a second straight control. The slopes are
`0.0841…0.0924` turns/residue, close to the nominal B-DNA value
`1/10.5 = 0.0952`. The transported-control open differential is *more*
positive: mean `+1.326217`, 95% CI `[1.123543,1.499466]`, versus the nominal
mean `+0.608511`. This rules out a global local-phase/control-slope error as
the source of the positive open sign. Its reconstructed-centreline closure is
still unstable (`+0.062389`, CI `[−4.807035,4.734935]`), so no physical
closure is promoted (`wrapped-nucleosome-transported-control.csv`).

The paper’s own SHT observable is now exported separately from the Gauss
diagnostics.  Using the tube-profile `axis_winding_turns` values, the matched
wrapped-minus-straight differential is negative for all ten structures: mean
`−0.074718` turns, 95% CI `[−0.139551,−0.037440]`
(`wrapped-nucleosome-paper-sht-winding.csv`). This is a non-trivial positive
validation of the paper’s projected left-handed superhelical winding and its
negative-pitch convention. It must not be called topological writhe: the open
Gauss estimator remains positive and closure-gated.

I also tested a cubic Hermite entry/exit bridge with tangent-matched endpoint
derivatives and explicit `0.5×/1×/2×` chord handle lengths.  The dedicated
`wrapped-nucleosome-hermite-closure.csv` shows scale-dependent strand values
(3AN2 even changes sign) and centreline values spanning about
`−10.4…+11.7` turns.  The smoother bridge therefore does not supply a
converged physical closure; it is rejected rather than promoted.

I also implemented the four-point planar axis closure used in chromatin-array
writhe calculations, with explicit `1×/3×/10×` axial margins and a lateral
offset tied to the aligned duplex separation.  On these isolated core-DNA
chains it produces closure-dominated strand values (`~21.8–28.0` turns) and
mixed centreline values (`−12.7…+9.7` turns).  The method requires actual
entry/exit linker geometry; without it, this adaptation is rejected and not
used as the primary estimator (`wrapped-nucleosome-planar-closure.csv`).
