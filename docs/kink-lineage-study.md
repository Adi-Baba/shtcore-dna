# Kink–lineage colocalization study (pre-registered)

**Frozen:** 2026-12-04, before any K(h) lineage scoring of this cohort.

**Status:** protocol frozen; implementation and scoring next. This is an
exploratory, pre-registered study, not a confirmatory clinical claim.

## Question

In protein-bound DNA duplexes, do interior `K(h)` lineage merge/split events
colocalize with geometric kink peaks more than expected by chance?

## Claim under test

`K(h)` lineage topology marks protein-induced DNA kinks.

This is a geometric claim. It does not claim flexibility, persistence length,
nucleosome energetics, or causality.

## Data

- Source: `PDB/dataset/hard_dataset/structures/*.cif` (5,999 entries).
- Unit: one DNA duplex with exactly two DNA `label_asym_id` chains.
- Chain rule: automatic exactly-two-chain selection only. Files with fewer
  or more DNA chains are excluded with a counted reason. No manual chain
  picking.
- Protein label: structure is **protein-complexed** iff any
  `_entity_poly.type` value contains `polypeptide` (case-insensitive);
  otherwise **DNA-only**. This rule is code, not judgment.
- This cohort was used previously for unrelated curvature and parity work.
  It is not a pristine held-out set. The K(h)-lineage endpoint has not been
  scored before.

### Split

Entries are split deterministically by `sha1(entry_id)` first hex digit:

- even: **validation** split, used for the primary test.
- odd: **discovery** split, used only for descriptive feasibility and power;
  never used to change thresholds.

No entry moves between splits after scoring starts.

## Geometry

### Kink

- Paired C4' centerline: midpoint of strand-0 and strand-1 C4' coordinates
  by ordered residue index, up to the shorter strand.
- Smooth with `geometry::smooth_centerline`, window = **3** residues.
- Curvature: Menger curvature of each interior triplet.
- Kink prominence: `max(curvature) / median(curvature)` over interior
  points. `kink_present = prominence >= 2.0`.
- Threshold `2.0` is inherited from the frozen bend protocol; it is not tuned
  here.
- Kink residue = index of maximum curvature.

### Lineage events

- Use `HelicalSettings` defaults: PCA axis, 100 requested slices,
  `tube_radius = 1.0 Å`, `cell_size = 0.125 Å`.
- Interior slices: indices from `floor(0.10 * (n-1))` through
  `ceil(0.90 * (n-1))`, inclusive.
- Primary event class: `merge` or `split` lineage events whose node slice is
  interior.
- Map an interior event component to the nearest centerline residue in the
  section's orthonormal frame: minimize
  `(h_i - h)^2 + (u_i - c_u)^2 + (v_i - c_v)^2`, where `(c_u, c_v)` is the
  lineage node centroid and `h` its height. Ties resolve to the lower residue
  index.
- `near_kink = |event_residue - kink_residue| <= 3` residues.

#### Pre-scoring mapping amendment (2026-12-04)

The first draft mapped a slice by projected height alone. A labelled
non-hypothesis pilot on `1AOI` showed that this is many-to-one for bent and
wrapped duplexes: several residues share a projected height, and an event at
the 82nd percentile mapped to residue 0. Height-only mapping was therefore
degenerate before any cohort scoring. The amendment keeps the height term but
uses the in-plane component centroid to break the folding ambiguity. No
threshold, null, split, endpoint, or power rule changed.

## Primary endpoint

Event-level colocalization on the **validation split**, restricted to
protein-complexed structures with `kink_present`.

- Observed: fraction of interior merge/split events with `near_kink = true`.
- Null: uniform event placement over interior residues,
  `p_null = (2 * 3 + 1) / interior_residues`, capped at 1.
- Effect: `observed - p_null`.
- 95% CI: cluster bootstrap by structure, 5,000 resamples, seed `20261204`.
- PASS iff CI lower bound > 0 **and** observed - null >= 0.10.
- Minimum power gate: at least 40 kink-present protein-complexed structures
  and at least 40 interior merge/split events in the validation split.
  Below either gate: verdict **NO POWER**, not PASS or FAIL.

## Secondary / controls

All secondary results are descriptive unless stated.

1. Same colocalization test on DNA-only structures. A positive effect there
   means intrinsic bending, not a protein-specific signal.
2. Interaction: protein-complexed effect minus DNA-only effect, cluster
   bootstrap CI.
3. Interior merge/split rate per slice, kink-present vs kink-absent, within
   protein-complexed structures; report length and resolution distributions.
4. Prominence as a continuous score, not a binary class.
5. Shuffled-event null: permute event slice positions within each structure.

No secondary result can rescue a failed primary.

## Falsification and reporting

- Primary CI includes zero or effect < 0.10: **FAIL**.
- Power gate unmet: **NO POWER**.
- If DNA-only shows the same or larger effect: protein-specific claim
  **FAILS**, even if the primary CI is positive.
- Report all exclusions, skip reasons, counts, and effect sizes.
- Do not move thresholds, smoothing window, or event class after scoring.
- Negative result is reported as the result.

## Reproducibility

- Runner: `target/release/kink-lineage`.
- Analysis: `python3 scripts/kink_lineage_analysis.py`.
- Statistics seed: `20261204`.
- Raw per-structure CSV and analysis summary are checked in under
  `results/kink-lineage/`.
