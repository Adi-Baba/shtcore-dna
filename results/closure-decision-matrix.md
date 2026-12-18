# Open-curve closure decision matrix

This is the current promotion gate for the signed `ΔWr` estimator.  Values
below are diagnostics from the ten-entry core panel; they are not silently
interchanged estimands.

| Candidate convention | Observed panel behavior | Decision |
| --- | --- | --- |
| Open edge-vector / Simpson differential | Positive aggregate `0.6085` turns, 95% CI `[0.5536, 0.6608]`; mirror antisymmetry and edge/Simpson agreement pass | Keep as frozen primary open-curve diagnostic; biological sign not promoted |
| Direct endpoint polygon closure | Closed differential `9.1–27.0` turns versus open `0.43–0.77` | Reject: endpoint bridge dominates |
| Strand tangent extension, 1×/2×/4× | Negative for all ten at every scale; aggregate about `−0.163/−0.239/−0.287` turns | Keep as sign diagnostic only; magnitude is not closure-converged |
| Reconstructed centreline tangent extension | Across scales and entries, approximately `−11.4…+8.7` turns | Reject: no stable sign or scale |
| Indicatrix homotopy, branch `k=+2` | Stable under 20/40/80 steps and linear/quadratic/smooth-step schedules; aggregate negative CI | Candidate physical closure, still needs independent entry/exit justification |
| Homotopy residue bootstrap | Broad intervals cross zero (`~−3.9…+3.0`) | Reject as converged uncertainty model |
| Homotopy 50%-chain overlapping blocks | Narrower, but still zero-crossing for every entry (`~−3.9…+1.5`) | Correlation artifact partly resolved; promotion still rejected |
| Cubic Hermite entry/exit bridge, 0.5×/1×/2× chord handles | Strand deltas mostly positive and scale-dependent; 3AN2 is negative; centreline spans about `−10.4…+11.7` turns | Reject: smooth tangent matching does not converge to a shared physical sign |
| Four-point planar axis closure, `1×/3×/10×` axial margins | Strand deltas are closure-dominated at `~21.8–28.0` turns; centreline spans about `−12.7…+9.7` turns | Reject: the linker-style bridge is not a valid single-core differential without actual entry/exit linkers |
| Linker-containing 7XX6 panel | Strand closure `−9.47…−9.68`, centreline closure `+6.21…+7.42` | Separate endpoint regime; do not pool |
| 7XX6 core windows, trim 8–14 bp/side | Nominal 10.5-bp control gives `−5.91…−5.01`, but observed-phase control gives `+4.79…+5.18`; centreline remains `−19.3…+35.3` | Control-estimand sensitivity; not a convention-independent writhe result |
| 7XX6 phase interpolation | Every trim window crosses smoothly from negative at 0.25 interpolation to near-zero at 0.50 and positive at 0.75 | Sign transition is control-model dependent, not a numerical branch jump |
| 7XX6 phase-crossing bootstrap | Seven trim windows: mean crossing `0.4883`, 95% CI `[0.4801,0.4947]` | Control sensitivity is reproducible; it does not identify the physical reference |
| Ten-core coordinate-morph control | All ten remain positive across nominal→observed morph; no crossings | 7XX6 transition is structure/endpoint-specific, not a universal panel artifact |
| Ten-core morph midpoint quadrature | Edge and Simpson deltas agree for all ten (`2.51…3.40` turns; exported disagreement `0`) | No midpoint quadrature artifact |
| Ten-core reconstructed-centreline homotopy | Mean `−0.000750` turns, 95% CI `[−0.063510,0.049814]`; all block CIs cross zero | Predeclared mixed/unstable result: tube/closure limitation, not writhe support |
| Endpoint-conditioned geodesic tangent loop, 4/8/16/32 subdivisions | Centreline mean `−0.075118` turns, 95% CI `[−0.632811,0.344868]`; identical at all four refinements; strand values span `−8.07…20.19` | Numerically converged but mixed and branch/control dominated; reject as a physical promotion |
| Endpoint-conditioned geodesic 50%-chain windows | Window mean `−0.175244` turns, 95% CI `[−0.515914,0.151418]`; most per-entry intervals cross zero and 3AN2/2PYO/1KX5/1KX4 are strongly window-sensitive | Structure-preserving uncertainty confirms closure instability; do not promote or tune defaults |
| Deposited local phase/pitch orientation map | Local phase slope positive for all ten (`0.021734…0.057505` turns/residue); 9/10 centreline pitches negative, 3AN2 near zero | Coordinate handedness agrees with paper convention; no global reflection permitted. Control/closure estimand remains unresolved |
| Parallel-transport local-twist control | Local slopes `0.0841…0.0924` turns/residue; open mean `+1.326217`, 95% CI `[1.123543,1.499466]`; centreline `+0.062389`, CI `[−4.807035,4.734935]` | Positive open sign survives a bending-independent control; centreline closure remains unusable |
| Paper SHT projected axis-winding differential | Negative for all ten; mean `−0.074718` turns, 95% CI `[−0.139551,−0.037440]` | Supports the paper’s left-handed superhelical-winding observable; it is a projected proxy, not a replacement for full Gauss writhe |

## Gate decision

The core-only coordinates do not identify a physical entry/exit closure. Every
tested bridge is either closure-dominated, scale/window-sensitive, or
zero-crossing at the reconstructed centreline. The paper-faithful observable
that *is* identifiable is the tube-profile projected axis winding, exported in
`wrapped-nucleosome-paper-sht-winding.csv`. Full open-curve `ΔWr` remains a
sign-gated diagnostic, and all defaults remain frozen. See
`results/closure-identifiability.md` for the no-go evidence and the precise
reopening condition.

The geodesic tangent-indicatrix rationale follows the Maggs/Fuller treatment
used for chromatin writhe ([Barbi, Mozziconacci & Victor, 2005](https://www.lptmc.jussieu.fr/user/barbi/ARTreprints/PhysRevEVictor.pdf)).
The four-point planar construction is adapted from the explicit open-DNA
closure described for chromatin trajectories ([Topological diversity of
chromatin fibers](https://pmc.ncbi.nlm.nih.gov/articles/PMC5271602/), §2.2).
