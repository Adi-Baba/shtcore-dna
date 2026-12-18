# Hard-dataset superhelical-apex audit

Run date: 2026-11-18.  The analysis uses the Rust paper-tube engine in
`target/release/analyze`; the legacy Gaussian/PCA proxy is not used.  The
PCA axis is used for the cohort sweep, and raw Theorem-5 anisotropy is run on
the explicitly deposited supercoiling candidates.

## Input and assignment gate

The hard dataset contains 6,000 downloaded structures, 1,813 nonredundant
records, and 1,008 curated two-strand DNA duplex records.  The full
`sequence-sht` join completed for 1,005 records.  The three remaining records
are the documented DNA/RNA or unresolved-chain exclusions; they are not
silently coerced into DNA.

The residue-to-section audit is decisive for this question.  Of the 1,005
successful records, 477 have at least one strand with `Mixed` projected axial
order.  Only 521 records have the expected opposite monotone orders
(`Increasing|Decreasing` or `Decreasing|Increasing`).  A mixed order means
that one axial height can correspond to multiple contour positions, so a
sequence-to-height energy join is not identifiable for that record.

The complete assignment and sequence tables are:

- `results/hard-apex-sequence/sequence-sht-assignment-audit.csv`
- `results/hard-apex-sequence/sequence-sht-joined-steps.csv`
- `results/hard-apex-sequence/sequence-sht-summary.csv`

## Cohort result

At 32 slices and 0.50 Å raster spacing, 1,005/1,008 profiles completed.
355/1,005 had `max K(h)>2`; this is an SHT multipass signature, but it is
not by itself proof of a superhelical apex because the cohort is dominated by
protein-bound short duplexes and projected looped geometries.

The exploratory slice correlation across all 355 multipass rows was a mean
Spearman correlation of 0.1896 (bootstrap 95% interval [0.1649, 0.2131])
between multipass/axis-winding score and lower sequence-model energy.  This
number is not a valid biological result: most rows fail the monotone
sequence-to-axis assignment gate.  After enforcing the gate, only two
multipass records remain (`1A1F` and `5F8A`), so the estimate is 0.2148 with
a two-structure interval [0.0213, 0.4083].  This is not sufficient evidence
for a sequence-dependent superhelical-apex law.

The reproducible reducer is `scripts/hard_apex_cohort.py`; its outputs are
`results/hard-apex-geometric.csv` and `results/hard-apex-bootstrap.csv`.

## Explicit supercoiling structures

The metadata search found four directly relevant records:

| entry | title class | PCA max K | sequence order | inference status |
|---|---|---:|---|---|
| 8SZW | negatively supercoiled, open duplex | 3 | Mixed\|Mixed | no identifiable sequence join |
| 8T02 | negatively supercoiled, unwinding duplex | 4 | Mixed\|Mixed | no identifiable sequence join |
| 8T00 | negatively supercoiled, closed duplex | 4 | Mixed\|Mixed | no identifiable sequence join |
| 1ZYF | supercoiling-responsive site | 2 | Increasing\|Decreasing | no multipass apex |

At 32/0.50 Å, PCA convergence to 0.25 Å failed for all four under the
prespecified gates.  Component counts happened to agree, but area drift was
about 4.5–6.0%, centroid drift 0.25–0.43 Å, and normalized second-moment
drift reached about 1.7–83 Å².  The putative PCA apex slices also move between
the coarse and refined grids.

The raw Theorem-5 search is numerically much less stable on these structures.
At 32/0.50 Å it reports max K values 9, 10, 11, and 5 for
8SZW/8T02/8T00/1ZYF, respectively, versus PCA values 3, 4, 4, and 2.  The
raw axis changes the selected geometry enough that the convergence comparator
cannot pair the coarse and fine sections and returns
`cannot compare profiles sampled at different heights`.  This is a model/axis
stability failure, not evidence for extra physical crossings.

The candidate outputs are:

- `results/hard-superhelical-geometric.csv`
- `results/hard-superhelical-pca-0p25-64.csv`
- `results/hard-superhelical-raw-0p50.csv`
- `results/hard-superhelical-raw-0p25-64.csv`
- `results/hard-superhelical-sequence/`

## Verdict

**Inconclusive / no causal support.**  The supplied structures demonstrate
that the engine can rasterize and report multipass sections, but they do not
provide a valid, converged, sequence-indexed test of why superhelical apices
form.  The three explicit negatively-supercoiled structures fail the
sequence-to-axis identifiability gate; the one monotone-ordered responsive
site has no `K>2` apex; and raw-axis results are resolution/axis unstable.

The next scientifically valid dataset must contain sequence-matched
supercoiled constructs or simulation snapshots with the same force/torque and
protein state, a contour-based residue mapping for looped DNA, straight
controls, and independent apex labels or energetics.  Until that exists, a
positive correlation from the mixed-order exploratory rows must not be
reported as a discovery.

## Contour-aware follow-up

`src/sht/contour_slice_assignment.rs` and `src/bin/contour-apex.rs` now retain
all residue-segment crossings of every section.  A single projected height is
never converted into one residue.  Component hits are conservative
moment-derived candidates and carry candidate counts; max-`K` sections are
reported as one or more contour windows.

At the 32-slice, 0.50 Å PCA run:

| entry | max K | contour apex window(s) | PCA lineage events (birth/death/merge/split) |
|---|---:|---|---:|
| 8SZW | 3 | strand 0 segment 22; strand 1 segment 4 | 5/5/0/0 |
| 8T02 | 4 | strand 0 segment 2; strand 1 segments 15–21 | 8/4/2/0 |
| 8T00 | 4 | slices 24–26; strand 0 segments 17–24; strand 1 segments 2–8 | 7/5/1/0 |
| 1ZYF | 2 | none (`K≥3` absent) | 2/2/0/0 |

The refined 64-slice, 0.25 Å PCA run splits some apex sets into multiple
windows: 8SZW has windows at slices 7 and 53, and 8T02 at slices 43 and 51.
8T00 remains a broad window (slices 49–53).  This is evidence that the
apex locator is still resolution-sensitive, even though the contour mapping
itself preserves the repeated intervals instead of hiding them.

Raw Theorem-5 at 32×0.50 Å gives max K values 9, 10, 11, and 5 for
8SZW/8T02/8T00/1ZYF.  Its selected axis differs from the PCA axis by 87.4°,
89.2°, 88.7°, and 84.8°, respectively.  These are axis-instability/model
diagnostics, not additional physical crossings.

No signed `ΔWr` is reported for these four entries: none has a
sequence-matched straight control with shared endpoint/tangent closure.  The
CLI emits this explicitly as
`not_identifiable_no_matched_straight_control`.

Contour outputs are under `results/hard-superhelical-contour/`.  The full Rust
test gate now passes 100 library tests, 12 paper fixtures, and all binaries.
