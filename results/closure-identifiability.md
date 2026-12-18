# Open-curve closure identifiability decision

## Question

Can the ten core nucleosome coordinate pairs identify a paper-faithful
topological `ΔWr` with an open strand and a matched straight control?

## Evidence

The candidate closure families were implemented as independent diagnostics and
tested on signed analytic fixtures, mirrors, reversals, and the real panel:

| Candidate | Ten-core result | Decision |
| --- | --- | --- |
| Direct endpoint polygon | Closed differentials `9.1…27.0` turns versus open `0.43…0.77` | Endpoint bridge dominates |
| Strand tangent extension | Negative at 1×/2×/4×, but scale-dependent | Sign diagnostic only |
| Centreline tangent extension | Approximately `−11.4…+8.7` turns | No stable axis sign |
| Indicatrix homotopy | Strand aggregate negative, but centreline mean `−0.000750`, CI `[−0.063510,0.049814]` | Axis result crosses zero |
| Geodesic endpoint loop | Centreline mean `−0.075118`, CI `[−0.632811,0.344868]`; invariant at 4/8/16/32 subdivisions | Numerically converged but non-identifying |
| Geodesic 50%-chain windows | Mean `−0.175244`, CI `[−0.515914,0.151418]` | Window/endpoint sensitivity remains |
| Hermite and planar bridges | Mixed, handle/margin dominated centreline signs | Reject |
| 7XX6 linker/core controls | Smooth nominal→observed phase zero crossing near `0.4883` | Control estimand not physically selected |

The same panel has a separate, converged positive result for the paper's
actual SHT projected axis-winding differential: negative for all ten, mean
`−0.074718`, 95% CI `[−0.139551,−0.037440]`. That observable is defined by
the tube sections and does not require closing an open Gauss curve.

## Decision

No physical open-curve Gauss closure is selected for the core-only structures.
This is an explicit non-identifiability result, not a missing implementation:
the available coordinates do not contain a justified entry/exit/linker map,
and every tested surrogate fails the predeclared stability or estimand test.
The production output therefore keeps:

1. paper SHT axis winding as the paper-faithful superhelical observable;
2. open edge/Simpson `ΔWr` as a sign-gated geometric diagnostic only; and
3. all physical closure candidates and their CIs as auditable no-go outputs.

No sign flip, writhe threshold, axis change, or acceptance-default change is
allowed on the basis of an unresolved open closure. A future dataset with
deposited entry/exit/linker geometry can reopen this gate.
