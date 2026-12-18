# K(h) tube-section analysis: frozen protocol

## Why this exists

The Gaussian-kernel slicer assumes one duplex cross-section per
slice. On wrapped DNA every slice cuts several turns
(99/99 mixed on 4 nucleosomes vs 0 on straight controls —
`results/nucleosome-writhe.md`), collapsing centroids to the
superhelix axis. True tube-section analysis — intersect the
tube with planes, cluster into connected components K(h),
track components across heights — is the documented remedy
(doc §2.2, §6) that was never implemented.

## Scope (deliberately narrow)

Per-slice connected-component segmentation of C4' atoms +
greedy cross-height tracking into threads. No branching
topology beyond birth/death logging; no nucleosome verdicts
in this phase.

## Frozen rules (set before seeing any fixture output)

- **Slab:** hard slab |h − c| ≤ kernel/2 around each center
  (kernel 3.4 Å, same constant as the smoother — no new
  length scale introduced).
- **Interior slices:** middle 50% by index (25th–75th
  percentile). Edge slices legitimately contain partial
  support and are excluded from component-count assertions.
- **Tube-coordinate map (wrapped fixture):** straight-duplex
  point p = (x, y, z) maps via φ = z/a with
  a = √(R² + (P/2π)²) to C(φ) + x·e_r(φ) + y·e₂(φ), where
  C(φ) = (R cosφ, R sinφ, (P/2π)φ), e_r = (cosφ, sinφ, 0),
  T = (−R sinφ, R cosφ, P/2π)/a, e₂ = T × e_r. Straight
  segment length preserved along the axis; the duplex
  centerline (x = y = 0) maps exactly onto C(φ).
- **Linkage:** single-linkage clustering on 3D Euclidean
  distance with threshold = 2.5 × median C4' nearest-neighbor
  distance, computed per structure (adaptive, no per-fixture
  tuning). Rationale: along-strand neighbors sit ~1
  nearest-neighbor unit apart; distinct tube passes are
  several units apart in any duplex-like geometry.
- **Tracking:** greedy nearest-centroid matching across
  adjacent slices; unmatched clusters open/close threads
  (birth/death logged, not resolved).
- **Synthetic fixtures (exact, deterministic):**
  1. Straight ideal duplex (21 bp, 10.5 bp/turn, 3.4 Å
     rise, 7 Å radius): every interior slice must yield
     exactly 2 components, and tracking must recover the
     two known strands (≥99% residue agreement).
  2. Wrapped duplex (129 C4' per strand): the same straight
     duplex mapped onto a superhelix (R = 42 Å, pitch
     24 Å/turn, ≈1.64 turns) via the tube-coordinate map
     below, preserving local B-DNA geometry — multi-pass
     detection: fraction of interior slices with ≥3
     components must exceed the straight-duplex fraction
     by > 0.5 (straight expectation: 0.0; wrapped
     expectation: ~1.0).
  3. Wrapped strand writhe via RESIDUE ORDER (not tracking):
     DIFFERENTIAL vs a straight control (see amendment-d):
     Δ = Wr(wrapped strand) − Wr(straight control strand),
     control = identical local construction, straight axis.
     Δ vs dense-sampled centerline writhe (self-consistent
     reference, NOT an analytic target — see below):
     Δ sign negative, |Δ − center| < 0.3,
     convergence of Δ (not absolute Wr) < 0.2,
     Simpson cross-check < 0.05, mirror antisymmetry exact,
     growth with turns (|Wr_half| < |Wr_full|/2) with Simpson
     agreement on the short coil. Linear scaling is NOT
     asserted — open-curve end effects dominate below one
     turn. Absolute strand writhe is
     local-winding-dominated (|Wr| >> |center|) and is
     asserted as such — it must NOT equal the centerline.
     Tracking is deliberately NOT used here — greedy
     matching cannot resolve branch points where cut-count
     changes, and pretending otherwise would be dishonest.
     On the dropped analytic target: no closed-form writhe
     number for this coil is established from the docs, so
     none is asserted. The fixture is built right-handed
     (torsion τ > 0; τ > 0 ⟺ right-handed is the standard
     differential-geometry convention, stated as cited
     premise) then mirrored (x → −x) to left-handed,
     matching the nucleosome story; mirror antisymmetry in
     the test locks the sign convention empirically.
- **Real nucleosomes: OUT.** No threshold test on real
  wrapped DNA in this phase (same gate as before). The
  fixtures above are the entire verdict basis.

## Known risks (named before implementation)

- Single-linkage chaining: one bridging atom can merge
  distinct passes. Mitigated by the adaptive threshold
  (2.5× median NN distance) but not eliminated; a chaining
  failure shows up as interior slices with FEWER components
  than passes present, i.e. it fails the multi-pass test
  in the detectable direction.
- Tie-breaking in greedy matching is by index order
  (deterministic). On symmetric configurations this is
  arbitrary but reproducible; the straight-duplex test
  pins the behavior.
- The wrapped fixture is an idealized coiled coil, not a
  nucleosome replica (uniform superhelix, no histone
  contacts, no sequence-dependent distortion). It validates
  the machinery, not biology.

## Falsification / failure modes (named in advance)

- Straight duplex ≠ 2 clean threads → segmentation wrong;
  fix the rule, do not relax the criterion.
- Wrapped multi-pass fraction ≤ 0.5 above straight →
  segmentation or threshold wrong; same rule.
- Wrapped strand writhe fails any check (wrong Δ sign,
  Δ/centerline disagreement beyond 0.3, unconverged Δ,
  Simpson mismatch, failed mirror antisymmetry, no growth
  with turns) → integral or fixture wrong; same rule.
  No analytic-number assertion exists to fail — the
  checks above are the contract.
- If no rule passes all fixtures: report the failure with
  numbers, do not ship a tuned threshold.
- Real-nucleosome descriptives, if ever printed, carry no
  verdict weight.

## Audit amendment (2026-11-18)

The synthetic contracts above now pass for the reusable B/A/Z, superhelix,
kink, merge/split, and mirror fixtures. The ten-structure real-data run has
also completed, but its open-curve differential writhe is positive
(`+0.430` to `+0.769` turns) under the implementation's frozen right-handed
reference. That is recorded as a wrong-sign convention verdict, not as a
biological conclusion. A direct final-to-first closure was measured as a
sensitivity only and is endpoint-bridge dominated (`+9.1` to `+27.0` turns),
so it is not a valid replacement for the open estimator. No threshold or
axis default is changed until a physical entry/exit closure is independently
justified.

An additional tangent-extension diagnostic is now recorded at 1×, 2×, and 4×
reference extension. It is negative for every one of the ten structures at
all three scales (mean −0.163, −0.239, and −0.287 turns). This supports the
interpretation that the open positive sign is an endpoint-convention effect,
but the tangent path remains diagnostic until the paper's exact closure is
specified.
