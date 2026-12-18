# Amendment D — strand writhe is differential, not absolute (2026-11-16)

## What the protocol said

`docs/tube-sections.md` (as amended): strand Gauss writhe vs dense
centerline writhe must agree within |diff| < 0.5, justified by an
O((r0/R)^2) backbone-offset envelope.

## Why it was wrong

A backbone strand polyline is itself a helix (~12 B-DNA turns over
129 residues). Its Gauss writhe therefore contains the LOCAL helical
winding (~+3.97 measured on the straight control, unmirrored) on top
of any superhelical contribution. The centerline contains only the
superhelical part (~+0.43). They differ by ~4, not by O((r0/R)^2).
The envelope rationale confused the AXIS curve (which does follow
the centerline to that order) with the backbone strands (which coil
around the axis). No implementation can make absolute strand writhe
equal centerline writhe — the old criterion demanded unphysical
cancellation.

## Replacement (no new physics invented)

The superhelical contribution is isolated DIFFERENTIALLY:

    Δ = Wr(wrapped strand) − Wr(straight control strand)

where the control has identical local construction (129 residues,
same radius/rise/phase, same mirror) and a straight axis. The local
winding cancels; Δ carries only the superhelical deformation and
must match the centerline writhe: sign negative, |Δ − center| < 0.3.

## Status of the old numbers

The earlier-passing absolute-agreement values came from the buggy
`gauss_writhe` (wraparound differences + unnormalized 4x scale) and
are discarded, not explained. The corrected edge-vector
implementation reproduces the straight-control value (+3.97 ≈ 12.3
turns × ~0.32/turn local helix writhe) consistent with Fuller's
tangent-indicatrix estimate — an independent sanity anchor, not a
fitted target.

## Further corrections inside this amendment

- Convergence applies to Δ (wrapped-minus-control), not to absolute
  strand writhe: half-resolution sampling coarsens the LOCAL helix
  (5.25 samples/B-turn), whose discretization error cancels only in
  the difference.
- Linear scaling with turns is DROPPED, replaced by monotonic growth
  plus Simpson agreement on the short coil: open-curve end effects
  are O(1) while bulk writhe grows with turns, so the sub-one-turn
  coil is end-dominated (both methods must still agree there).

## What is asserted as new physics

That a backbone strand's writhe decomposes into local + superhelical
parts recoverable by subtraction. This is standard ribbon geometry
(Calugareanu-White-Fuller neighborhood), applied, not discovered.
The test additionally pins |Wr_wrapped strand| >> |center| to lock
in the lesson: strand writhe is local-dominated.
