# Incremental validity of C4′ shape primitives over curvature

**Frozen:** 2026-12-04, before any primitive scoring of this cohort.

**Status:** protocol frozen; implementation and scoring next.

## Question

In exactly-two-DNA-chain duplexes, does a small set of C4′ centerline
primitives add predictive information about the protein-complexed label
beyond mean curvature and length?

## Claim under test

Local shape beyond gross curvature carries incremental information about
protein association.

This is a predictive, associational claim about a confounded structural
label. It is **not** a kink claim, **not** a protein-contact claim, **not**
a flexibility claim, and **not** causal. A positive result means only that
the primitives rank the available label better than curvature plus length.

## Why this study, and what it cannot fix

The kink–lineage study failed: interior `K(h)` merge/split events did not
colocalize with geometric kink peaks. The remaining structural label in
the repository is `protein_complexed` (any `_entity_poly.type` containing
`polypeptide`), the same label used by the curvature SUPPORTS result.

That label is coarse and confounded: it records the presence of a
polypeptide anywhere in the entry, not contact with the duplex. Length,
crystal packing, and resolution are not fully controlled. This protocol
controls length explicitly and uses it as a baseline feature; it cannot
remove packing or resolution confounding. A positive is therefore an
association result, not a mechanism.

No external plectoneme labels are available; the nucleosome-function
cohort has sequences but no C4′ coordinates. This study does not substitute
for external validation.

## Data

- Source: `PDB/dataset/hard_dataset/structures/*.cif` (5,999 entries).
- Unit: one DNA duplex with exactly two DNA `label_asym_id` chains.
- Chain rule: automatic exactly-two-chain selection only. No manual chain
  picking.
- Protein label: `protein_complexed` iff any `_entity_poly.type` value
  contains `polypeptide` (case-insensitive); otherwise DNA-only. Code, not
  judgment.
- Length window: `paired_residues` in **[10, 25]** inclusive. This is the
  widest window that retains at least 200 free validation structures. The
  free set is short (median 10 residues); without the window the label is
  dominated by a length difference. Entries outside the window are
  excluded with a counted reason.
- Minimum for primitives: 8 paired residues (the window already enforces
  at least 10).
- The cohort is not pristine and is not an external replication set. The
  split is internal.

### Census (design information, not outcome)

Computed from the frozen kink–lineage per-structure CSV before any
primitive scoring:

| split | complexed | free |
|---|---:|---:|
| discovery (odd sha1) | 741 | 213 |
| validation (even sha1) | 781 | 203 |

## Split

Entries are split deterministically by `sha1(entry_id)` first hex digit,
identical to the kink–lineage study:

- even: **validation** split, used for the primary test.
- odd: **discovery** split, used to fit the models.

No entry moves between splits after scoring starts. Models are fit on
discovery only and evaluated on validation only.

## Preprocessing (frozen)

- Paired C4′ centerline: midpoint of strand-0 and strand-1 C4′ coordinates
  by ordered residue index, up to the shorter strand.
- Smooth with `geometry::smooth_centerline`, window = **3** residues.
- Menger curvature on every interior triplet.

This is the same preprocessing as the frozen kink metric, so the only
change is the feature set, not the centerline.

## Features

All features are computed from the smoothed paired centerline and are
invariant to rigid motion.

### Baseline `B`

1. `mean_curvature`: mean Menger curvature over interior triplets, Å⁻¹.
2. `log_length`: `ln(paired_residues)`.
3. `log_length_sq`: `ln(paired_residues)²`.

### Candidate `B + C`

4. `log1p_prominence`: `ln(1 + max_curvature / max(median_curvature, 1e-12))`;
   the raw ratio is `1.0` for an exactly straight centerline. The `log1p`
   is frozen to tame the ill-conditioned tail when the median curvature is
   numerically near zero.
5. `curvature_sd`: population standard deviation of Menger curvature.
6. `torsion_abs_mean`: let `t_i` be the unit tangent and
   `b_i = normalize(t_i × t_{i+1})` the unit binormal. Then
   `torsion_abs_mean = mean_i acos(clamp(b_i · b_{i+1}, -1, 1))`.
   Zero for a planar centerline.
7. `bend_direction_coherence`: for each interior triplet with a
   non-degenerate bend, `d_i = normalize((t_out - t_in) - ((t_out - t_in)·t_in) t_in)`.
   The feature is the mean resultant length `|mean_i d_i|` over those
   triplets, in `[0, 1]`; `0.0` if there is no non-degenerate bend. A
   C-shaped bend is coherent (near 1); a closed loop, S-shape, or helix
   cancels toward 0.

The four candidate features target what mean curvature does not: sharpness,
dispersion, out-of-plane torsion, and global coherence of the bend
direction.

## Model (frozen)

- L2-regularized logistic regression.
- Features standardized with discovery-split mean and standard deviation;
  the intercept is not penalized.
- Objective: sum logistic log-loss + `0.5 * λ * ||w||²`, with `λ = 1.0`
  on standardized coefficients (the common `C = 1` convention).
- Fit by Newton / IRLS for a fixed 50 iterations. No hyperparameter search,
  no feature selection, no early stopping on validation.
- Baseline model uses `B`; candidate model uses `B + C`.
- Both models are fit once on discovery and evaluated once on validation.

## Primary endpoint

`ΔAUC = AUC(candidate) − AUC(baseline)` on the validation split.

PASS requires **all** of:

1. bootstrap 95% CI lower bound for `ΔAUC` > 0;
2. point estimate `ΔAUC >= 0.03`;
3. permutation `p <= 0.05`.

Bootstrap: 5,000 resamples over validation structures, seed `20261204`.

## Secondary endpoints (descriptive)

- `ΔBrier` and `Δlog-loss` (candidate − baseline; negative is better).
- Validation AUC of each model alone.
- Length-stratified `ΔAUC` for `[10, 15]` and `[16, 25]`.
- Calibration of the candidate model.

Secondary results are descriptive and cannot rescue a failed primary. A
confirmatory use would require Holm correction across the listed tests.

## Null and ablations

- **Permutation null:** shuffle the labels independently within the discovery
  and validation splits 2,000 times, refit both models on the permuted
  discovery split, and evaluate against the permuted validation labels. `p`
  is the fraction of null `ΔAUC` values at least the observed `ΔAUC`. Seed
  `20261204`.
- **Length-only ablation:** AUC of `log_length` and `log_length_sq` alone,
  to show how much of the baseline is length.
- **Curvature-only ablation:** AUC of `mean_curvature` alone.

## Power gate

The validation split must contain at least **200 complexed** and **100
free** structures in `[10, 25]`. Otherwise the verdict is `NO POWER`.

## Verdict

- `PASS`: all three primary conditions hold.
- `FAIL`: otherwise. A null or negative `ΔAUC` is reported as a negative
  result.
- `NO POWER`: the power gate fails.

No threshold, window, feature, or model setting may change after scoring
starts.

## Scope honesty

- The label is protein presence, not protein–DNA contact.
- Length is controlled but not eliminated; packing and resolution are not
  controlled.
- A positive result does not validate `K(h)` lineage, kink detection, or
  any flexibility claim.
- A negative result means these primitives do not beat curvature plus
  length on this label; it does not prove the primitives are physically
  meaningless.

## Implementation

- `src/sht/primitives.rs`: frozen primitive definitions and tests.
- `src/bin/shape-primitives.rs`: deterministic batch runner.
- `scripts/incremental_validity_analysis.py`: split, model, bootstrap,
  permutation, verdict.
- `scripts/test_incremental_validity_analysis.py`: analysis contract tests.
- Outputs under `results/incremental-validity/`.
