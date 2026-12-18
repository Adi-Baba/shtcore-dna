# Geometric DNA shape families

`src/sht/geometry.rs` is the reproducible fixture layer for SHT validation.
It deliberately generates ordered C4'-like centerlines rather than pretending
to be an atomistic structure generator.  Every family returns two ordered
strands, so the same coordinates can feed tube sections, lineage, twist, and
the signed differential-writhe module.

## Local duplexes

For sample index `i`, local phase is

`a_i = phase + s (i / bp_per_turn) 2π`,

where `s = sign(handedness)`.  Strand `j` is

`r_{i,j} = (R cos(a_i + jπ), R sin(a_i + jπ), i rise)`.

The constructors use explicit fixture values:

| family | rise (Å) | radius (Å) | samples/turn | handedness |
|---|---:|---:|---:|---:|
| B-like | 3.4 | 7.0 | 10.5 | +1 |
| A-like | 2.6 | 11.0 | 11.0 | +1 |
| Z-like | 3.7 | 6.5 | 12.0 | −1 |

The Z-like fixture alternates radius by 8% to expose a minimal backbone
zig-zag.  These numbers define test geometry only; they are not a replacement
for structure-specific crystallographic parameters.

## Transported superhelix and nucleosome-like wrap

The local duplex is transported on

`C(φ) = (R cosφ, R sinφ, (P/2π)φ)`,

with a radial/normal material frame.  `superhelix` keeps the local phase tied
to residue order while changing only the centerline.  The
`superhelix_with_local_handedness` constructor separates the sign of `P` from
the sign of local duplex twist; this is required for the paper convention.
The convenience `wrapped_nucleosome_like` fixture uses 1.65 centreline turns,
42 Å radius, negative 24 Å pitch/turn, positive local B-DNA twist, and a 7 Å
local duplex radius.  It is a controlled multi-pass geometry, not a biological
nucleosome model.

## Kink and mirror controls

`kinked_duplex` applies a cubic smooth-step rotation over a declared interval.
It changes the global tangent while preserving residue count and local strand
identity.  The SHT test requires that a localized bend not be classified as a
wrapped multi-pass tube.  `mirror_x` must reverse the signed writhe exactly;
`reverse_both` tests traversal-order invariance; `centerline` and
`max_half_separation` provide structural sanity checks.

## Analytic polypeptide-backbone fixtures (geometry only)

`alpha_helix` is a single ordered trace with canonical Cα parameters
(3.6 residues/turn, 1.5 Å rise, 2.3 Å radius). It is a graph over its
axis, so `K(h) = 1` on every interior section is an analytic contract;
the tilted tangent makes each section the oblique ellipse `π·r0²/cos α`,
strictly larger than the perpendicular disk. `coiled_coil` winds two such
chains on a common superhelix with independent superhelix/local
handedness signs; the default is the natural combination (left-handed
superhelix of right-handed helices) with a compressed pitch that exposes
multipass projection as an analytic stress choice, not a natural-pitch
claim. `mirror_trace` is the single-trace mirror companion to `mirror_x`.

These fixtures exercise the rasterizer only. DNA twist units, base
pairing, and sequence energetics do not transfer, so the protein suite
(`tests/protein_geometry.rs`) asserts turn counts, section topology,
mirror behavior, and rigid-motion stability — never DNA twist values and
never a biological claim.

A thread-phase/orbit extension (`sht::thread`, `tests/thread_phase.rs`)
adds per-lineage-thread anisotropy-phase and centroid-orbit slope/linearity
gates, a two-density convergence audit (coarse sampling aliases fast phase
rotation into confidently wrong ramps), and a minimum spanned-turns rule.
All gates are fixed on analytic helix/strand fixtures. On the six-backbone
real-structure panel the hardened classifier promotes zero threads: axially
aligned helices give near-circular (orientation-free) sections,
superhelical winding dominates centroid orbits, and fragmented threads fail
convergence. A hierarchy-aware residual twist
(`geometry::residual_twist_phase`, `tests/residual_phase.rs`) rotates each
trace about its own smoothed axis per 13-residue window; it validates on
the same panel (helical chains ≥ 0.40 helical windows, beta chains < 0.15,
GFP margin flagged thin). PDBe DSSP labels score it per residue
(`io::dssp`, `sht::eval`, `dssp-score`): 2ZTA sensitivity 1.00, 1MBN 0.867
with zero sheet false positives; held-out 1E0L clean while 1R69 fails the
fraction bar because all five DSSP helices are shorter than the window —
the classifier measures long-helix content. The AF-GFP block is
corroborated by deposited-1GFL firing over the same DSSP short-helix
cluster. A fixture-accepted 9-residue window extends coverage to 9–12-res
helices (6/6 pooled detection; >12 stays 7/7) and passes all predeclared
held-out rules on four fresh folds (1VII, 1HDD, 1CRN sheet-FP 0, 1L2Y
as-is), with quantified costs: sub-9-residue detection unreliable, GFP
twisted barrel fires more sheet windows at w9 than w13. See
`results/protein-backbone-controls/`.

## Current evidence

The fixture suite validates B/A/Z two-component sections, kink-versus-
multipass separation, superhelix component proliferation, merge/split
lineage, rigid-motion stability, and exact mirror sign reversal.  It does not
resolve the open-curve nucleosome sign convention: the real-data audit still
requires an independently justified entry/exit or tangent closure before any
physical handedness mapping is changed.

The analytic wrapped-superhelix fixture also exercises the indicatrix branch
resolver. A straight-control homotopy is stable at 20/40/80 steps and
reverses exactly under mirroring; this validates branch mechanics, not a
biological writhe magnitude.

## Generated observables

`results/geometric-shape-observables.csv` is generated by
`cargo run --release --bin geometry-fixtures`.  The current fine-resolution
descriptors are:

| fixture | fine `K` mean/max | multipass fraction | fine twist (turns) | centerline curvature mean/max | strand writhe / mirror | centerline writhe / mirror |
|---|---:|---:|---:|---:|---:|---:|
| B-like | 2.00/2 | 0 | +5.963 | 0/0 | +1.895/−1.895 | 0/0 |
| A-like | 2.00/2 | 0 | +5.698 | 0/0 | +2.982/−2.982 | 0/0 |
| Z-like | 2.00/2 | 0 | −5.213 | 0/0 | −1.101/+1.101 | 0/0 |
| plectoneme | 8.53/10 | 1 | −0.483 | 0.111/0.111 | +9.282/−9.282 | +0.765/−0.765 |
| wrapped coil | 6.63/9 | 1 | −0.008 | 0.055/0.055 | +1.666/−1.666 | −0.469/+0.469 |
| kinked duplex | 2.00/2 | 0 | −0.063 | 0.008/0.147 | +1.860/−1.860 | +0.110/−0.109 |

The kink control is especially useful: its curvature maximum and large
centroid displacement increase, but `K` stays exactly two and the multipass
fraction stays zero. That separates bending/axis-obliquity from genuine
multi-pass topology. Raw area, centroid radius, anisotropy, and mean `θ` are
also retained in the CSV for direct Theorem-5/moment comparisons.

The wrapped fixture now follows the paper convention explicitly: local DNA
twist remains positive while the transported superhelix pitch is negative.
Its strand writhe is positive because it contains the local helical term, but
the reconstructed centreline writhe is negative (`−0.469`), demonstrating
why the strand and paper-axis estimands must not be conflated.

The same report compares PCA with a deliberately bounded raw Theorem-5 search.
At this fixture-report budget, B/A/Z axes differ from PCA by about `75.5°`,
the plectoneme by `64.9°`, and the kink by `87.9°`, while the wrapped coil is
aligned. Raw-axis `K` can consequently inflate on simple helices. This is an
identifiability/convergence warning, not a biological result; production axis
defaults remain unchanged until the raw search itself is refined and audited.
