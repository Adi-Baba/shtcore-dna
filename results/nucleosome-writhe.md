# Nucleosome Gauss-writhe validation: SCOPE LIMITATION (prespecified gate)

Question was whether the true Gauss writhe recovers the ~1.65
left-handed wraps of nucleosomal DNA. Per the frozen protocol
(`docs/nucleosome-writhe.md`), the slice-purity diagnostic gate
runs FIRST, and a mixed result stops the study — no threshold
test, no re-analysis.

## Diagnostic result: all slices mixed

Per-slice contributing C4' atoms (weight > 1% of slice max),
grouped into contiguous sequence blocks per strand. A clean
slice has exactly one block per strand:

| Structure | Slices | Mixed slices |
|---|---|---|
| 1AOI (nucleosome) | 99 | 99 |
| 1KX3 (nucleosome) | 99 | 99 |
| 3AN2 (nucleosome) | 99 | 99 |
| 2PYO (nucleosome) | 99 | 99 |
| 102D (straight control) | 38 | 0 |
| 1BNA (straight control) | 39 | 0 |

The diagnostic itself is validated: straight duplexes score 0,
wrapped duplexes score 99/99. This is not a close call.

## Verdict: SCOPE LIMITATION — threshold test NOT run

SHT slicing assumes one duplex cross-section per slice. On
wrapped DNA every slice cuts several turns, and the
Gaussian-weighted centroid collapses toward the superhelix
axis (symptoms visible even without the diagnostic: 1AOI
mean omega 26,291 vs ~80 for straight duplexes; centroid
twist +1.94 turns on a left-handed wrap — a nonsense sign
produced by averaging across turns). Twist, writhe, and sigma
from such slices do not measure the wrapped molecule; they
measure the collapse artifact.

This does NOT falsify the SHT math and does NOT validate the
writhe machinery on real wrapped DNA — the test was never
applicable, and per the frozen rule it was not run. What is
established: the current implementation (Gaussian-kernel
slicing around PCA heights) is valid for extended duplexes
only. Wrapped DNA needs true tube-section analysis —
intersecting the actual tube surface per plane and clustering
connected components — which this codebase does not implement.

## Standing

- Handedness, bending, parity results: untouched (all on
  extended duplexes, where slices are clean).
- Nucleosome writhe: untested and untestable in this codebase.
  Any future claim about wrapped DNA must first replace the
  slicing scheme, then re-validate from synthetic wrapped
  tubes upward.
