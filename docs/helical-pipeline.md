# Helical SHT paper pipeline

`sht::helical::analyze_helical` is the sole executable implementation of
the section model in `SHT_DNA/TxT/HelixDNA_SHT.pdf.txt`. The former Gaussian
pipeline and its legacy CLI path were retired after the paper pipeline gained
component/lineage CSV coverage and structural validation.

## Input geometry

Each selected DNA chain is an ordered C4' polyline `gamma_j`. With
configured radius `r0`, the represented solid is the union

`Omega = union_j { p : dist(p, gamma_j) <= r0 }`.

For a selected height axis `ell` and plane `pi_h = {p : <p, ell> = h}`, the
implementation numerically evaluates `Omega intersect pi_h` using
square transverse cells. Membership is exact with respect to the
polyline-tube distance test at each cell centre. Thus cell size is a
quadrature parameter, not a biological parameter.

Cells are four-neighbour connected into components. At every height
the profile retains the full component list, hence `K(h)`, and for
each component reports raw invariants:

- `A = integral 1 dxdy`
- `Mx, My = integral x dxdy, integral y dxdy`
- `Qxx, Qyy, Qxy = integral x^2 dxdy, integral y^2 dxdy, integral xy dxdy`

The aggregate moments are the sums over components exactly as in the
paper. `C(h) = (Mx/A, My/A)`. These are intentionally raw moments.

Adjacent sections are connected into an explicit directed lineage graph.
The graph retains all admissible links under declared motion and area
gates. A node with zero predecessors is a birth; one with zero
successors is a death; one-to-many and many-to-one neighborhoods are
reported as splits and merges. The implementation never picks an
arbitrary continuation through a branch point. Unbranched paths are
available only where the graph proves they are unique.

A component with neither an admissible predecessor nor successor is
recorded as `Isolated`, rather than being misleadingly called both a
birth and a death.

## CSV evidence tables

`--csv slices.csv` exports the aggregate, one-row-per-height profile.
It is deliberately not the only export. Paper-mode callers can also
request the following independently reproducible tables:

- `--components-csv components.csv`: one row for each connected
  component, including raw `A`, `M`, `Q`, and transverse centroid.
- `--lineage-nodes-csv nodes.csv`: component nodes with their stable
  node id, slice/component position, height, area, and centroid.
- `--lineage-edges-csv edges.csv`: every admissible directed edge and
  its distance, area-change, and deterministic ranking score.
- `--lineage-events-csv events.csv`: per-node birth, death,
  continuation, split, merge, ambiguity, or isolation classification.

Every table includes entry id, selected axis mode, and raster cell size.
The node id is the referential key joining the three lineage tables.
No CSV exporter collapses a branch into a guessed one-to-one thread.

## Derived signals

`psi(h) = atan2(2Qxy, Qxx-Qyy)` and `theta = psi/2`. The code unwraps
`psi` before differentiating, then reports
`rho_twist = (1/(4*pi)) dpsi/dh` and its ordinary trapezoidal total.

The paper's `phi(h) = atan2(Cy, Cx)` is also reported as
`rho_axis_winding`. It is explicitly named a projected winding proxy:
the angle is undefined at the transverse origin, is skipped below a
configurable radius, and is not labelled Gauss writhe or linking
number.

## Numerical acceptance

For any scientific run, rerun at a smaller `--cell-size` and require
the reported `K(h)`, integrated twist, and moments to converge within
a predeclared tolerance. The default 0.125 Å cell width is an empirical
starting resolution from the curated-structure convergence sample, not
a claim of exactness. The slicer fails closed if its global transverse
grid exceeds `max_cells`.

The CLI can make this required check explicit: pass
`--check-convergence 2` to rerun at half the cell width and print
component-count, moment, centroid, twist, and winding deltas plus a
pass/fail result under the library's default criteria. The detailed
report is also available through `sht::convergence` for callers that
need a frozen, study-specific acceptance threshold.

## Theorem-5 raw anisotropy axis search

`--axis raw-anisotropy` evaluates the paper's raw Theorem-5 objective
directly on these tube-plane sections:

`E(ell) = integral ((Qxx-Qyy)^2 + 4 Qxy^2) dh`.

It uses no Gaussian section, central-moment substitution, or retired
rotation-path objective. The deterministic bounded search scores the
PCA direction, a Fibonacci-sphere set of directions, then local
refinements; PCA is retained as a baseline candidate, so the returned
axis cannot score lower than PCA for the same discretization. The
search settings are explicit in `RawAxisSearchSettings` because every
candidate performs a complete raster section evaluation.

`Pca` remains the default practical axis: the structural sample gave no
evidence that the more expensive raw search should become default. The
raw search is an
implementation of the stated numerical objective, not a claim that a
coarse raster has found a unique physical axis. Production use must
include a cell-size convergence run and, before defaults are tightened,
the planned analytic-fixture and structural-dataset validation.

Wrapped-DNA research is separate from the projected axis-winding proxy. The
new `sht::writhe` module computes polygonal Gauss writhe on an ordered strand
and subtracts a matched straight control. No wrapped-DNA sign claim is valid
until its edge-vector and Simpson estimates agree under refinement and mirror
symmetry.
