# Kink–lineage colocalization report

> Pre-registered exploratory study. Protocol: `docs/kink-lineage-study.md`.
> This is a geometric colocalization test, not a flexibility or causal claim.

## Verdict

**FAIL**

- Protein-specific control: `not_assessed`
- Power gate: PASS (1420/40 structures, 686/40 events)

## Primary endpoint (validation split, protein-complexed, kink present)

| observed near fraction | null fraction | effect | 95% CI | permutation p | structures | events |
|---:|---:|---:|---:|---:|---:|---:|
| 0.0773 | 0.1510 | -0.0737 | [-0.1990, -0.0055] | 1.0000 | 1420 | 686 |

PASS requires CI lower > 0 and effect >= 0.10.

Event-bearing structures: 100 of 1420. The cluster bootstrap resamples structures, so the effective sample is governed by event-bearing structures, not the raw event count.

## Controls (validation split)

| group | observed | null | effect | 95% CI | structures | events |
|---|---:|---:|---:|---:|---:|---:|
| protein-complexed | 0.0773 | 0.1510 | -0.0737 | [-0.1990, -0.0055] | 1420 | 686 |
| DNA-only | 0.6667 | 0.3172 | 0.3495 | [0.1275, 0.5882] | 272 | 9 |

Protein-minus-DNA-only interaction: -0.4232 (95% CI [-0.6826, -0.2070], available=True).

A DNA-only effect at least as large as the protein effect falsifies the
protein-specific claim. Underpowered DNA control is reported, not rescued.
The DNA-only control has 9 events, below the 20-event descriptive threshold, so its effect and the interaction CI cannot establish protein specificity.

Secondary endpoints are descriptive. No secondary result can rescue a
failed primary, so no confirmatory multiplicity-adjusted claim is made
here; a future confirmatory use would require Holm correction across the
listed secondary tests.

## Discovery split (descriptive only)

Effect -0.0605 (95% CI [-0.0943, -0.0393]), 435 events. The discovery split never changes thresholds and is not a verdict. It is
a deterministic internal holdout from the same hard dataset, not an
external replication cohort.

## Post-hoc diagnostics (added after scoring; not the verdict)

The frozen null uses `7 / interior_residues` for every event. When the
±3-residue window crosses the interior boundary, the truly reachable window
is shorter, so the frozen null is conservative and can create a spurious
negative effect. These checks diagnose that possibility. They cannot change
the pre-registered verdict and are not confirmatory.

| check | observed | null | effect | 95% CI | events |
|---|---:|---:|---:|---:|---:|
| frozen primary | 0.0773 | 0.1510 | -0.0737 | [-0.1990, -0.0055] | 686 |
| boundary-corrected null | 0.0773 | 0.1274 | -0.0501 | [-0.1803, 0.0210] | 686 |
| events mapped inside the interior residue window | 0.2011 | 0.2057 | -0.0045 | [-0.1252, 0.1275] | 179 |
| >=20 paired residues, peak inside interior | 0.0395 | 0.1035 | -0.0640 | [-0.1118, -0.0243] | 152 |

Circular-shift null p (event positions shifted within each structure, preserving event spacing and the kink): 0.794.

Structures in the long/interior-kink check: 423.

## Interpretation

The pre-registered claim is **not supported**. The frozen primary effect
is negative and its CI excludes zero on the negative side. Boundary
correction moves the estimate toward zero and its CI includes zero;
restricting to events that map inside the interior residue window gives
an effect indistinguishable from zero; the circular-shift null is
consistent with no alignment. No diagnostic produces the prespecified
positive effect of at least 0.10. This is a negative result, not a
rescued claim. The DNA-only control is too sparse to establish
protein specificity either way.

## Prominence (continuous, validation split, kink-present structures)

| group | structures | median | 95% CI |
|---|---:|---:|---:|
| protein-complexed | 1420 | 17.1900 | [16.3748, 18.1072] |
| DNA-only | 272 | 19.7430 | [17.3213, 23.2361] |

## Cohort accounting

- Total CIF entries: 5999
- Included: 3513
- Skipped: 2486
- Protein-complexed / DNA-only (included): 2882 / 631
- Interior merge/split events: 1139
- Kink-present structures whose peak is inside the interior residue window: 1126 / 3386
- Events whose mapped residue fell outside the interior residue window: 795 / 1139
- Validation / discovery included structures: 1755 / 1758

Skip reasons:

| reason | count |
|---|---:|
| `structure_error: automatic selection requires exactly two DNA chains; found 4` | 931 |
| `structure_error: automatic selection requires exactly two DNA chains; found 1` | 789 |
| `structure_error: automatic selection requires exactly two DNA chains; found 3` | 396 |
| `structure_error: automatic selection requires exactly two DNA chains; found 6` | 128 |
| `structure_error: automatic selection requires exactly two DNA chains; found 8` | 94 |
| `kink_error: kink analysis needs at least four paired residues` | 35 |
| `structure_error: automatic selection requires exactly two DNA chains; found 0` | 24 |
| `structure_error: automatic selection requires exactly two DNA chains; found 12` | 16 |
| `structure_error: automatic selection requires exactly two DNA chains; found 5` | 16 |
| `structure_error: automatic selection requires exactly two DNA chains; found 7` | 15 |
| `structure_error: no ATOM records` | 8 |
| `centerline_error: kink centerline needs at least two paired residues` | 6 |
| `structure_error: automatic selection requires exactly two DNA chains; found 60` | 5 |
| `structure_error: automatic selection requires exactly two DNA chains; found 9` | 5 |
| `structure_error: automatic selection requires exactly two DNA chains; found 11` | 4 |
| `structure_error: automatic selection requires exactly two DNA chains; found 10` | 3 |
| `structure_error: automatic selection requires exactly two DNA chains; found 24` | 3 |
| `structure_error: automatic selection requires exactly two DNA chains; found 16` | 2 |
| `structure_error: automatic selection requires exactly two DNA chains; found 120` | 1 |
| `structure_error: automatic selection requires exactly two DNA chains; found 162` | 1 |
| `structure_error: automatic selection requires exactly two DNA chains; found 192` | 1 |
| `structure_error: automatic selection requires exactly two DNA chains; found 195` | 1 |
| `structure_error: automatic selection requires exactly two DNA chains; found 37` | 1 |
| `structure_error: automatic selection requires exactly two DNA chains; found 455` | 1 |

## Provenance

- Structures CSV: `results/kink-lineage/cohort-structures.csv`
- Events CSV: `results/kink-lineage/cohort-events.csv`
- Seed: 20261204
- Bootstrap resamples: 5000
- Permutation resamples: 20000
- No threshold, smoothing window, event class, split, or null was changed
  after cohort scoring. The only pre-scoring amendment is the documented
  height-only to full-frame event-residue mapping fix.
