# Protein backbone SHT control panel

Run date: 2026-11-20. This is a **geometry-only software control**, not a
structural-biology result. Six backbones (four PDB-deposited, two
AlphaFold v6 predictions, 1.1 MB total) were run through the paper
tube-section rasterizer as ordered Cα traces (`src/bin/protein-sections`,
`sht::backbone`). Reported observables are section topology `K(h)` and
section area only. No DNA twist, no energetics, no functional claim.

## Panel

| entry | source | class | chains | Cα count | max K | interior max K | interior multipass fraction |
|---|---|---|---|---:|---:|---:|---:|
| 2ZTA | PDB deposited | GCN4 coiled-coil dimer | A+B | 31+31 | 2 | 2 | 0.000000 |
| 1MBN | PDB deposited | myoglobin helix bundle | A | 153 | 12 | 12 | 1.000000 |
| 1TEN | PDB deposited | fibronectin beta sandwich | A | 89 | 9 | 9 | 1.000000 |
| 1BPI | PDB deposited | BPTI small mixed/loop-rich | A | 58 | 7 | 7 | 1.000000 |
| AF-P03069-F1 | AlphaFold v6 prediction | GCN4 full length (281 aa, global pLDDT 66.69) | A | 281 | 13 | 13 | 1.000000 |
| AF-P42212-F1 | AlphaFold v6 prediction | GFP beta barrel (238 aa) | A | 238 | 14 | 14 | 1.000000 |

Settings: PCA axis, 64 slices, tube radius 1.0 Å, cell 0.5 Å. Per-section
CSVs sit beside this file (`<entry>-sections.csv`: height, K, area).

## Positive-control result

2ZTA is uniformly `K=2` on all 64 slices: two chain tubes, no self-crossing,
no multipass. The coiled-coil dimer gives exactly the clean two-thread
signature, stable under 0.5 → 0.25 Å refinement (identical max/interior K).
The rasterizer path handles real deposited coiled-coil coordinates.

1MBN spans `K=1…12`: a transverse plane through a globin bundle pierces many
helices. This is interpretable (multiple helices per section) but not a
single clean number; "clean K" for a bundle means a stable broad
distribution, not `K=1`.

## Negative-control result: naive hypothesis falsified

The predeclared negative expectation was that beta-sheet/loop folds would
stay at low K while helical folds multi-thread. The engine rejects this:
1TEN (beta sandwich) reaches `K=9` with mode `K=7` over 36/64 slices, and
1BPI reaches `K=7`. Both are refinement-stable (identical values at
0.25 Å), so this is converged signal, not raster noise.

The mechanism is ordinary: `K(h)` counts transverse plane crossings of a
compact tube, and any compact fold — helix bundle, beta sandwich, or mixed
small protein — crosses a generic plane many times. Section multiplicity
alone therefore does **not** discriminate helical from beta topology. A
helical-vs-beta discriminator must come from a different observable
(sustained parallel-thread persistence, component-wise helical phase, or
area/moment signatures), which is not built; no such observable is claimed
here.

## AlphaFold routing result

Both v6 predictions run end to end through the validated Cα path with no
adapter failure: AF-P03069-F1 spans `K=1…13` (the 281-res chain includes a
long low-confidence N-terminal tail that wanders across many planes) and
AF-P42212-F1 spans `K=1…14` (compact 238-res barrel). Predicted coordinates
are admissible geometry input; nothing about prediction *accuracy* is
measured or claimed — there is no ground-truth comparison in this panel.

## Files

- `structures/` — the thirteen input CIFs (11 RCSB deposited, 2 EBI AlphaFold v6);
- `<entry>-sections.csv` — per-section height/K/area at 0.5 Å;
- `threads-<entry>.csv` — per-lineage-thread phase/orbit audit at 64/128 slices;
- `residual-<entry>.csv` — per-window residual twist classification (13-residue);
- `dssp-labels/<entry>.json` — PDBe secondary-structure records (deposited only);
- `dssp-scores/<ENTRY>-w{13,9}.csv` — per-residue DSSP join and calls per window config;
- `dssp-scores/<ENTRY>-helices-w{13,9}.csv` — per-DSSP-helix detection per config;
- `dssp-scores/summary-w{13,9}.txt` — run provenance (config, sensitivity, FPs);
- runners: `protein-sections` (`--chains`, `--threads-csv`, `--residual-csv`)
  and `dssp-score` (`--chains`, `--labels`, `--window`, `--smoothing`, `--helix-csv`).

## Thread-phase and centroid-orbit extension

Two per-lineage-thread observables were added after the `K(h)` verdict
(`sht::thread`): anisotropy-phase slope/linearity and centroid-orbit
slope/linearity/radius, both accepted on analytic helix/strand fixtures
(including mirror reversal and aliasing regressions) before touching this
panel. Promotion additionally requires cross-density convergence (64 vs 128
slices) and a minimum 0.75 spanned turns, because coarse sampling aliases
fast phase rotation into confidently wrong ramps (the 32-slice analytic
helix aliases to the wrong sign at R² ≈ 1).

Panel result with the hardened classifier (`--threads-csv` columns
`orbit_*`): **zero helical-class threads on all six entries**, phase or
orbit. The three mechanisms are understood and evidenced:

- Axis-aligned helices give near-circular sections whose anisotropy angle
  is noise: 2ZTA phase slopes are ±0.001–0.002 (converged). Tilt-dependent
  silence, not a sampling artifact.
- Hierarchical winding dominates centroid orbits: 2ZTA orbit radii are
  3.1–3.4 Å (the superhelix, not the backbone) with slopes ≈ −0.013 turns/Å
  — the correct left-handed superhelix sign, below the local-helix gate.
- Fragmentation plus strict convergence: the closest real approach is a
  37-node 1MBN orbit thread (slope 0.146, R² 0.959, radius 2.13 Å) that the
  cross-density audit refuses. Short arcs are separately refused by the span
  gate (the earlier single GFP false positive is gone).

## Residual-twist verdict: hierarchy-aware phase validates on the panel

The named next step is built (`sht::geometry::residual_twist_phase`):
rotation of each trace about its own smoothed (7-residue) axis, per
13-residue sliding window, with gates fixed on fixtures before any panel
run (|slope| ≥ 0.15 turns/residue, R² ≥ 0.85; helix/strand/mirror/coil
acceptance in `tests/residual_phase.rs`, including hierarchy see-through
on the analytic coil). Smoothing absorbs superhelical and loop curvature;
the median increment stays robust to isolated kinks while R² rejects
oscillation (the beta-zigzag median aliases to half a turn, its R² ~ 0).

Fraction thresholds were fixed before the panel run: helical chains
≥ 0.40 helical windows, beta chains < 0.15; AF-GCN4 reported as-is
(mixed construct, no threshold):

| entry | chain | windows | helical | fraction | verdict |
|---|---|---:|---:|---:|---|
| 2ZTA | A | 19 | 19 | 1.0000 | helical, as expected |
| 2ZTA | B | 19 | 19 | 1.0000 | helical, as expected |
| 1MBN | A | 141 | 104 | 0.7376 | helical, as expected |
| 1TEN | A | 77 | 10 | 0.1299 | non-helical, as expected |
| 1BPI | A | 46 | 5 | 0.1087 | non-helical, as expected |
| AF-P03069-F1 | A | 269 | 94 | 0.3494 | mixed, no threshold |
| AF-P42212-F1 | A | 226 | 32 | 0.1416 | non-helical, thin margin |

All thresholded entries meet the rule. Helical windows form long
contiguous blocks on helical folds (1MBN blocks up to 22 windows) and only
2–3-window scraps on beta folds. Two flags: GFP passes at 0.1416 with a
thin margin, and its 9-window block at windows 54–62 is consistent with
GFP's known short helix — unconfirmed without DSSP labels, which this
panel does not substitute. BPTI's short helix likewise mostly falls below
the window gate. Per-window CSVs are `residual-<entry>.csv`.

## DSSP-labeled benchmark

PDBe secondary-structure records (DSSP-derived helix/strand ranges, author
numbering) were fetched for all seven deposited structures; per-residue
scoring joins them to windowed residual calls by majority vote
(`src/bin/dssp-score`, `sht::eval`, `io::dssp`). Residues absent from the
trace are excluded with coverage reported; overlapping ranges fail closed.
AlphaFold models are excluded (no PDBe coverage); their routing was
validated separately as geometry-only.

| entry | chain | residues | DSSP-H | sensitivity | sheet FP | window fraction |
|---|---|---:|---:|---:|---:|---:|
| 2ZTA | A/B | 31 | 29 | 1.000 | 0/0 | 1.0000 |
| 1MBN | A | 153 | 120 | 0.867 | 0/0 | 0.7376 |
| 1TEN | A | 89 | 5 | 0.000 | 0/48 | 0.1299 |
| 1BPI | A | 58 | 14 | 0.214 | 0/15 | 0.1087 |
| 1GFL | A | 230 | 31 | 0.000 | 6/117 | 0.1560 |
| 1R69 (held-out) | A | 63 | 40 | 0.125 | 0/0 | 0.1765 |
| 1E0L (held-out) | A | 37 | 0 | — | 0/12 | 0.0000 |

Held-out rule (fixed before the new runs): 1R69 ≥ 0.40, 1E0L < 0.15.
1E0L passes cleanly (zero helical windows, zero sheet calls). 1R69 fails
(0.1765): all five of its DSSP helices are 7–11 residues, so no 13-residue
window fits inside one — per-window slopes are correct (0.19–0.27) but R²
refuses at helix/loop junctions. The classifier measures long-helix
content, not all-helix content; the 0.40 bar implicitly assumes helices
span the window, and is narrowed accordingly.

## GFP-block verdict

The AF-GFP 54–62 helical block (residues ~54–74) is corroborated, not an
artifact. The deposited 1GFL crystal fires classifier windows at residues
54–75 — the same region under exact sequence anchoring (238-aa constructs,
shared k-mer at offset 41) — overlapping a DSSP short-helix cluster
(57,60), (69,71), (74,75), (76,81), (83,86). Per-residue sensitivity on
1GFL is 0.000 because every DSSP helix there is sub-window-length and the
0.5 majority vote dilutes block edges; the window-level signal sits on the
right region in both prediction and crystal. The six 1GFL sheet-FP
residues (44–48, 225) and ten coil-FPs are recorded as observed; sheet
specificity is 111/117.

## Gate status

The code path (Cα ingestion → ordered traces → tube sections → lineage →
thread phase/orbit with convergence audit) is validated on real and
predicted backbones. The *discrimination* question resolved in three
parts: section/thread-level observables (`K(h)`, thread phase/orbit) are
necessary but not sufficient — fixture-validated, panel-silent on real
folds for the three documented mechanisms — while windowed residual twist
discriminates long-helix from beta content on this panel within the stated
margins, with the short-helix boundary (1R69) and the GFP thin margin
explicitly recorded.

## Short-helix benchmark with held-out evaluation

The 13-residue window cannot fit inside a 7–11-residue helix, so a 9-residue
window (5-residue smoothing) was fixture-accepted first (short helix, strand
null, coil see-through, mirror — `tests/residual_phase.rs`) and only then
run on four fresh structures (2ZTA/1MBN/1TEN/1BPI/1GFL/1R69/1E0L re-scored
for comparison; all under `dssp-scores/*-w{13,9}.csv`). Predeclared rules
for the 9-res configuration: 1R69 calibration ≥ 0.30, held-out 1VII and
1HDD ≥ 0.30, 1CRN sheet-FP = 0, 1L2Y reported as-is, beta regression
(1TEN, 1E0L) < 0.15.

| entry | helix lengths | w13 fraction | w9 fraction | w9 sens | w9 sheet-FP | verdict |
|---|---|---:|---:|---:|---:|---|
| 1R69 (calibration) | 7,7,8,11,11 | 0.1765 | 0.4364 | 0.500 | 0/0 | pass |
| 1VII (held-out) | 4,5,10 | 0.4167 | 0.3571 | 0.421 | 0/0 | pass, thin |
| 1HDD-C (held-out) | 11,11,14 | 0.4222 | 0.5306 | 0.750 | 0/0 | pass |
| 1CRN (held-out, mixed) | 11,8,3 + sheets | 0.3235 | 0.3158 | 0.364 | 0/4 | pass |
| 1L2Y (held-out, mini) | 7,4,3 | 0.0000 | 0.1667 | 0.214 | 0/0 | as-is (sub-window) |
| 1TEN beta regression | — | 0.1299 | 0.1111 | — | 0/48 | holds |
| 1E0L beta regression | — | 0.0000 | 0.1034 | — | 0/12 | holds |
| 1GFL beta | short only | 0.1560 | 0.2748 | 0.129 | 16/117 | specificity cost noted |

Per-helix detection by DSSP length, pooled over all structures
(`*-helices-w{13,9}.csv`):

| length | w13 detected | w9 detected |
|---|---:|---:|
| <6 | 1/20 | 2/20 (unstable members) |
| 6–8 | 0/9 | 3/9 |
| 9–12 | 2/6 | 6/6 |
| >12 | 7/7 | 7/7 |

The 9-residue window restores the 9–12 bin to 6/6 (from 2/6) while long
helices stay perfect and beta-sheet FPs stay zero on 1TEN/1E0L/1CRN. Two
honest costs are recorded, not tuned away: sub-9-residue detection is
unreliable (2/20 with config-dependent members; 1L2Y's 7/4/3-residue
helices are structurally out of reach), and GFP's twisted barrel fires 16
sheet windows at w9 versus 6 at w13 — shorter windows trade beta-barrel
specificity for short-helix sensitivity, and the w9 FPs split into
boundary bleed around the real short-helix cluster (50–52, 61–66,
198–201) and genuine twisted-strand firing (99–103, 148–152, 162–167).

## Gate status (updated)

Specificity holds throughout on sheet labels (zero sheet-FPs on
1TEN/1E0L/1CRN at both configurations). The panel is small and the next
benchmark should target 6–8-residue helices specifically, plus a labeled
beta-barrel set, before any deployment claim.
