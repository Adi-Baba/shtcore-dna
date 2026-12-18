# What shtdna-core measures

**Mathematical and implementation review · 17 December 2026**

**Follow-up with the original sources.** The [manuscript and coordinate verification](source-verification.md) extends this folder-only review. It tests the stated theorems, reproduces the structural cohorts and measures how strand ordering and numerical choices affect the conclusions below.

The strongest result in this folder is geometric. Given an axis, a tube radius and a sampling grid, the code can describe how many separate regions of a molecular trace a plane cuts, where they lie and how they change with height. On a well-sampled straight duplex the orientation of the two regions also recovers helical rotation. Wrapped structures expose a more difficult inverse problem. A plane can cut several different stretches of the same molecule, and a single average angle loses their identities.

Two findings matter before interpreting the research results. **The twist can have the wrong sign even when the convergence check passes.** Also, **the centerlines used in the two large studies can pair opposite ends of the duplex.** I reproduced the reported classification gain from the saved features. Its interpretation depends on resolving that correspondence.

**Guide** · [1D inversion](#2-the-one-dimensional-theorem-and-its-boundary) · [Sections](#3-from-coordinates-to-a-solid) · [Twist and axis selection](#4-why-the-twist-formula-works-and-when-it-fails) · [Writhe](#5-winding-relaxation-and-writhe-answer-different-questions) · [Pairing](#7-the-paired-centerline-assumption-changes-both-large-studies) · [Statistics](#8-statistical-evidence) · [Sequence](#9-sequence-information-and-thermodynamics) · [Proteins](#11-protein-analyses) · [Priorities](#13-what-to-address-first)

## Reading the evidence

| Question | What the folder supports | Main limitation |
|---|---|---|
| Can the code count separated tube sections? | Yes, at the specified scale. The analytic fixtures and deposited control tables are useful evidence. | Near contacts, radius, axis, raster orientation and spacing can change the count. |
| Does the phase measure helical rotation? | Yes for resolved, anisotropic sections dominated by one rotating pair. | Sparse height sampling can reverse the sign. Multipass sections combine several orientations. |
| Does maximizing anisotropy find the helix axis? | It failed on a controlled straight helix, even after centering. | The objective rewards extended sections, including longitudinal cuts. |
| Does the output determine supercoiling or linking number? | The code reports a particular projected winding proxy and several separate writhe estimates. | Open endpoints, reference curves and closure choices matter. |
| Do lineage events mark kinks? | The specified positive association failed on the stored cohort. | The putative pairing needs review. Secondary analyses mix slice and residue indices. |
| Do shape features improve prediction of a protein label? | The recorded held-out AUC gain reproduces exactly. | These features come from indexed midpoints. The label is polypeptide presence in an entry. |
| Does SHT add predictive value for experimentally measured plectoneme density? | No evaluation is available in this folder. | Zero validated label rows and no accepted matched trajectory panel. |

**Scope.** I used only the contents of `shtdna-core/`. I read the Rust implementation, Python reducers, tests, study protocols and stored outputs. I ran the tests, selected programs, numerical counterexamples and statistical checks described below. The source manuscripts and original large DNA coordinate collection referenced by the README lie outside the folder. I did not consult them. Statements about a “paper” or a theorem here refer to how the local code describes it. The repository has no local commit at HEAD, so the review cannot establish the timing of protocol registration or tie old files to a particular revision.

**Evidence labels.** “Rerun” means I executed the current implementation. “Recomputed” means I calculated a statistic from files in this folder. “Reported” means a local study supplies the number and I have not regenerated the underlying coordinates or measurements. Counterexamples test a specific assertion. They do not estimate how often the failure occurs outside the samples examined.

## 1. What is in the folder

The [workspace](../Cargo.toml) uses Rust 2024. The main crate `shtdna` has no third-party Rust dependencies. [shtdna-decoy](../shtdna-decoy/Cargo.toml) depends on it by path. There are 14 main binaries and one decoy evaluator. The Python scripts build cohorts, map outputs, evaluate statistics and test contracts. The roughly 1.9 GB checkout includes roughly 1.5 GB of build products in `target/`. The local `data/` directories are predominantly protein benchmarks.

| Computation | Main code | What enters the calculation |
|---|---|---|
| One-dimensional inversion | [sht1d.rs](../src/sht1d.rs) | A scalar function and integration bounds |
| DNA sections | [analyze](../src/bin/analyze.rs), [helical](../src/sht/helical.rs), [tube](../src/sht/tube.rs) | Two ordered C4′ traces |
| Branches and crossings | [lineage](../src/sht/lineage.rs), [contour-apex](../src/bin/contour-apex.rs) | Section components and original segments |
| Analytic shapes and writhe | [geometry-fixtures](../src/bin/geometry-fixtures.rs), [wrapped](../src/bin/wrapped.rs), [linker-closure](../src/bin/linker-closure.rs) | Generated curves or selected strands and control curves |
| Shape studies | [kink-lineage](../src/bin/kink-lineage.rs), [shape-primitives](../src/bin/shape-primitives.rs) | Indexed strand midpoints, with section events added for the kink study |
| Energetics and curvature | [sequence-sht](../src/bin/sequence-sht.rs), [replicate-cohort](../src/bin/replicate-cohort.rs), [curvature-baseline](../src/bin/curvature-baseline.rs) | Explicit base labels, conditions, replicates or construct sequences |
| Protein interfaces and function | [protein-features](../src/bin/protein-features.rs), [function-report](../src/bin/function-report.rs) | Selected protein atoms or independently labeled examples |
| Protein shape | [protein-sections](../src/bin/protein-sections.rs), [dssp-score](../src/bin/dssp-score.rs), [decoy-eval](../shtdna-decoy/src/bin/decoy-eval.rs) | Cα traces, secondary structure ranges, model and reference scores |

The distinctions in this table are important. The incremental-validity classifier never computes tube sections. The main decoy score uses residual rotation of a smoothed protein trace. Their performance cannot establish the predictive value of the DNA section transform.

## 2. The one-dimensional theorem and its boundary

In [sht1d.rs](../src/sht1d.rs#L1), suppose $f$ has a single minimum, grows on both tails and is strictly monotone on each side of the minimum. For $h$ above it, the **sublevel set** $\{x:f(x)\le h\}$ is one interval $[a(h),b(h)]$. The level set $f(x)=h$ consists of its endpoints. The source comment conflates the two.

Define the area and first moment between graph and horizontal line by

$$
A(h)=\int_{a(h)}^{b(h)}(h-f(x))\,dx,\qquad
M(h)=\int_{a(h)}^{b(h)}x(h-f(x))\,dx.
$$

The moving endpoints contribute zero on differentiation because $h-f(a)=h-f(b)=0$. At regular heights,

$$
A'=b-a,\qquad M'=\frac{b^2-a^2}{2},\qquad
\frac{M'}{A'}=\frac{a+b}{2}.
$$

Consequently $a=M'/A'-A'/2$ and $b=M'/A'+A'/2$. For $f(x)=(x-c)^2$, $A=4h^{3/2}/3$, $M=cA$, so the inverse gives $c\pm\sqrt h$. The center is the derivative ratio. For an asymmetric graph $M/A$ generally gives a different point.

**Numerical qualification.** The routines use 4,096 trapezoid panels and a height step of $10^{-4}$ for the derivative. They hold the integration bounds fixed while clipping negative integrands. At exact current endpoints the upper perturbation clips newly added area. Wider enclosing bounds avoid that truncation. As $A'$ approaches zero, the ratio becomes sensitive to noise. The tests supply analytic bounds or sampled branches. A general inverse from noisy tables would require derivative regularization and explicit support checks.

**Why this does not prove a 3D inverse.** One interval has two unknown endpoints. An arbitrary planar boundary has many more degrees of freedom than its six moments $A,M_x,M_y,Q_{xx},Q_{yy},Q_{xy}$. For example, a centered square and the same square rotated 45° have identical area, centroid, isotropic second moment and component count at every height of an extrusion. Even a height-dependent rotation preserves those moments. This is a counterexample for general sections, without making a uniqueness claim for every restricted tube family. Within the actual tube model, reversing one polyline or exchanging strand labels already preserves the entire solid while changing the sequence correspondence. Recovering residue order or base identity requires additional data.

## 3. From coordinates to a solid

The [structure dispatcher](../src/io/mod.rs) accepts PDB or mmCIF. PDB records are normalized to a common atom-site representation. The [mmCIF reader](../src/io/mmcif.rs#L553) selects the first ATOM model for ordinary runs, resolves author and label chain aliases, prefers blank alternate locations, breaks other ties with occupancy and identifier rules, selects C4′ and sorts each strand by residue identifier and insertion code. An explicit pair or exactly two discovered DNA chains is required. Selecting two chains does not establish base pairing. Consecutive retained coordinates are connected even across missing residues, so gaps can create artificial segments.

For ordered points $p_{ji}$ on two strands, let $\Gamma_j$ be the union of successive line segments. The [slicer](../src/sht/tube.rs#L115) represents the solid

$$
\Omega=\bigcup_{j=0}^1\{p:\operatorname{dist}(p,\Gamma_j)\le r\}.
$$

Each segment is thickened into a cylinder with round ends. The union counts overlap once. The default $r=1$ Å is the thickness around a trace. The 7 Å radius in the B-like fixture is the distance of a trace from the duplex axis. These are distinct parameters.

For a point $p$ and segment $[a,b]$, the closest point is $a+t(b-a)$, with

$$
t=\operatorname{clamp}\!\left(\frac{(p-a)\cdot(b-a)}{\|b-a\|^2},0,1\right).
$$

The code treats nearly zero-length segments as points. It first excludes segments whose height span, padded by $r$, cannot intersect the plane.

### Axis, frame and height

[Principal component analysis](../src/geom/axis.rs#L7) forms $C=N^{-1}\sum_i(p_i-\bar p)(p_i-\bar p)^\top$ from all retained points and finds the unit vector $\ell$ maximizing $\ell^\top C\ell$ using symmetric Jacobi rotations. Both strands enter by sample count. The largest absolute coordinate of the selected vector is made positive. This deterministic sign conveys no residue direction. A tied top eigenvalue is rejected. A small gap between the first two eigenvalues can still produce a highly unstable axis. Reporting that gap would be useful.

The [frame](../src/sht/frame.rs) projects the least-aligned Cartesian basis vector perpendicular to $\ell$, normalizes it to $u$ and sets $v=\ell\times u$. Then $p=xu+yv+h\ell$ and $h=p\cdot\ell$. Height is an axial projection, so a folded strand can revisit a height repeatedly. Axial length is the projected extent plus $2r$, which differs from contour length.

With $S$ slices, the plane centers are $h_i=h_{\min}+(i+1/2)(h_{\max}-h_{\min})/S$. The bounds include the tube end caps. Empty sections are dropped before building the profile and lineage. If a gap is skipped, two retained neighbors can be separated by several nominal height steps.

| Entry point | Slices | Transverse cell $d$ | Axis |
|---|---:|---:|---|
| `HelicalSettings::default`, including kink study | 100 | 0.125 Å | PCA |
| `analyze` CLI | 200 | 0.125 Å | PCA |
| `contour-apex` and `sequence-sht` | 32 | 0.50 Å | PCA |
| `protein-sections` | 64 | 0.50 Å | PCA |

The protein height range uses the Cα extrema without DNA end-cap padding. Comparisons between programs need explicit parameters.

### Raster and moments

[TubeSlicer::section](../src/sht/tube.rs#L184) evaluates the point-to-segment test at the center of each square cell. Four-neighbor flood fill labels the occupied regions. $K(h)$ is their count. Corner contact alone does not connect pixels.

For $z=(x,y)^\top$ and occupied cells $I$ in one region, the exported quadrature is

$$
A=d^2|I|,\qquad M=d^2\sum_{I}z,\qquad Q=d^2\sum_{I}zz^\top,\qquad c=M/A.
$$

The units are Å², Å³, Å⁴ and Å respectively. Boundary occupancy is approximate. Even an exactly occupied square contributes an additional $d^4/12$ to each diagonal if integrated as a whole square. This isotropic term cancels in the anisotropy difference. Boundary and connectivity errors remain.

Write $J=Q-Acc^\top$. If all coordinates translate by $t$, then $Q'=Q+Mt^\top+tM^\top+Att^\top$ and $c'=c+t$, giving $J'=J$. This explains the current use of **central moments for reported twist**. Raw moments remain useful for archival comparisons.

For components indexed by $k$, summing raw moments and then centering gives

$$
J_{\rm all}=\sum_k J_k+\sum_k A_k(c_k-c)(c_k-c)^\top.
$$

The second sum is the between-component separation. Centering each component before summing would lose precisely the orientation signal of a two-disk duplex.

## 4. Why the twist formula works, and when it fails

[helical.rs](../src/sht/helical.rs#L282) and [twist.rs](../src/sht/twist.rs#L63) use the complex number

$$
Z=(J_{xx}-J_{yy})+2iJ_{xy}=\int_{\Omega_h}[(x-c_x)+i(y-c_y)]^2\,dA.
$$

Its magnitude is the eigenvalue gap of $J$. Rotating a section by $\alpha$ multiplies $Z$ by $e^{2i\alpha}$. For two identical disks of area $a$ centered at $\pm R(\cos\theta,\sin\theta)$, their own circular moments cancel from $Z$, leaving

$$
Z=2aR^2e^{2i\theta}.
$$

Exchanging the disks gives the same section. Consequently the measurable orientation is a line with angle modulo $\pi$. The code computes $\psi=\arg Z$, unwraps **the doubled angle first**, then halves it. The twist density and total are

$$
\rho_{\rm twist}=\frac{1}{4\pi}\frac{d\,\operatorname{unwrap}(\psi)}{dh},
\qquad T_{\rm sec}=\int \rho_{\rm twist}\,dh.
$$

The CSV fields `psi_rad` and `theta_rad` contain wrapped angles. The density uses the unwrapped sequence. On a uniform grid the one-sided endpoint differences, central interior differences and trapezoidal integration telescope to the unwrapped endpoint change divided by $4\pi$. One mistaken branch adjustment of $2\pi$ in $\psi$ changes the total by half a turn. Irregular spacing after dropped samples removes the exact telescoping property.

**A geometric loss of information.** Two equal pairs at right angles give opposite complex contributions because $e^{2i(\theta+\pi/2)}=-e^{2i\theta}$. Four distinct regions can therefore give $K=4$ and $Z=0$. No principal angle exists there. More generally, a small perturbation produces $\delta\theta\approx\frac12\operatorname{Im}(\delta Z/Z)$. The code calls `atan2` without an anisotropy threshold. Near zero, tiny raster changes can dominate the phase. A usable diagnostic is $g=|Z|/\operatorname{tr}J$ when the trace is positive. Track $g$ and its stability on refinement, flag low-confidence heights, and unwrap only across supported consecutive ranges.

### Rerun — height aliasing survives the convergence check

The [B-like fixture](../src/sht/geometry.rs#L105) advances $2\pi/10.5$ radians and 3.4 Å per point. Its end-to-end design count is $(N-1)/10.5$ turns. With a pitch $P=35.7$ Å, unique local unwrapping of the ideal doubled angle requires

$$
|2\Delta\theta|<\pi \quad\Longrightarrow\quad \Delta h<P/4=8.925\ \text{Å}.
$$

That bound applies to an ideal constant-pitch phase. It does not guarantee resolution of a distorted or multipass section.

I used the public `b_dna(N)` generator, PCA, $r=1$ Å and the default [convergence check](../src/sht/convergence.rs#L94) from 0.125 to 0.0625 Å. Both rasters used the same height centers.

| Points per strand | Slices | Height step (Å) | Design turns | Reported turns at 0.125 Å | Change on refining $d$ | Gate |
|---:|---:|---:|---:|---:|---:|---|
| 22 | 8 | 9.175 | +2 | **−1.700402** | 0.000039 | Pass |
| 22 | 32 | 2.294 | +2 | +1.985659 | 0.000198 | Pass |
| 22 | 100 | 0.734 | +2 | +1.999753 | 0.000007 | Pass |
| 106 | 32 | 11.219 | +10 | **−5.757636** | 0.000402 | Pass |

At $N=106$, the sampled physical change is approximately $11.219/35.7=0.314$ turns per interval. The line orientation repeats every half-turn. The closest apparent change is $0.314-0.5=-0.186$ turns. Accumulating 31 intervals predicts approximately $-5.76$ turns, matching the measured error. An independent run at fixed $d=0.25$ Å gave −5.756989, +9.843546, +9.956574 and +9.991762 turns at 32, 48, 100 and 200 slices.

The check correctly answers a narrower question about **in-plane raster refinement**. It freezes the coarse axis, requires matching heights and counts, and by default allows 2% maximum area error, 0.10 Å centroid drift, 5 Å² error per raw $Q/A$ entry and 0.001 turns each for twist and projected winding. The axis tolerance is $10^{-6}$ radians. A frozen axis cannot reveal the sensitivity of an independently repeated axis search. The CLI prints the pass flag and exports the coarse profile even when the flag is false.

**A second failure is origin sensitivity.** Translating the 22-point, 32-slice example by 100 Å in $x$ left its central twist at 1.985659 turns. Its raw twist went from 1.985660 to −0.000068. The maximum raw $Q/A$ error rose from 0.116844 to 18.020582 Å², changing the convergence verdict from pass to fail. For coarse-minus-fine differences, translation adds $\Delta c\,t^\top+t\,\Delta c^\top$ to $\Delta(Q/A)$. Comparing $J/A$ in a common frame with a rotation-invariant matrix norm would remove that origin effect.

### Axis selection is a separate estimation problem

The two [anisotropy searches](../src/sht/helical.rs#L428) score an axis by

$$
E(\ell)=\int\left[(B_{xx}-B_{yy})^2+4B_{xy}^2\right]\,dh,
\qquad B=Q\text{ or }J.
$$

This is a squared eigenvalue-gap integral with units Å⁹. There is no reward for coherent angular motion. A wide, stationary section can outscore a smaller rotating pair. Centering removes the origin term, but the separation term remains. The bounded search tests PCA, 48 Fibonacci directions and four rounds of 16 refinements, with 24 scoring slices by default. Neither the discrete search nor the objective guarantees recovery of a physical helix axis. All three axis modes depend on successful PCA initialization.

**Rerun.** On the 22-point helix, evaluating centered energy with 48 slices and $d=0.25$ Å gave $1.45\times10^7$ along the true $z$ axis and $6.87\times10^9$ along $x$. The transverse cut scored about **474 times higher**. With the full default search, 48 output slices and $d=0.50$ Å, the centered winner was 89.78° from the helix axis with maximum $K=12$. The raw winner was 89.48° away with maximum $K=9$. PCA found $z$.

The [stored straight controls](../results/straight-control-panel/straight-control-summary.csv) show the same practical risk. PCA gave maximum $K=2$ for 1BNA, 102D and 111D at both reported settings. Raw-axis maxima reached 3, 5 and 5. On 102D, 84.375% of sections were multipass under the raw axis. PCA is the defensible starting point for elongated traces. Compact or curved structures need axis sensitivity and local contour analysis.

## 5. Winding, relaxation and writhe answer different questions

### Projected winding

[The current profile](../src/sht/helical.rs#L308) fits each transverse coordinate of $c(h)$ to an affine function of height. It subtracts that fit and the residual mean, yielding $r_i$. It takes the unwrapped angle of $r_i$ at radii at least 0.5 Å, differentiates on those retained heights, sets other densities to zero and integrates on the full grid with a $1/(2\pi)$ factor. With fewer than two retained points it reports zero. A zero can thus mean inadequate radial support. Differentiating across masked gaps also assumes a branch connection through those gaps.

Adding a linear drift to an existing centroid trace cancels in this operation. Actually tilting the cutting axis changes which points lie in every plane, so detrending cannot make the answer independent of the cutting direction.

[The relaxation reference](../src/sht/sigma.rs) is $T_0=\min(N_0,N_1)/10.5$. The displayed proxy is

$$
\sigma_{\rm axis}=\frac{T_{\rm sec}+W_{\rm axis}-T_0}{T_0}.
$$

An open trace with 22 points has 21 steps. Even with perfect two-turn recovery and zero winding, this convention gives $T_0=2.095238$ and $\sigma_{\rm axis}=-1/22=-0.04545$. The difference arises from endpoint counting. Report the convention, actual measured span and paired-step count before assigning a physical meaning. The code does not construct a closed ribbon or establish a linking number from these two projected signals.

### Gauss writhe

[The writhe module](../src/sht/writhe.rs#L305) separately evaluates the signed double integral

$$
\operatorname{Wr}(\gamma)=\frac{1}{4\pi}\iint
\frac{(\gamma(s)-\gamma(t))\cdot(\gamma'(s)\times\gamma'(t))}
{\|\gamma(s)-\gamma(t)\|^3}\,ds\,dt.
$$

For a polygonal chain, unordered nonadjacent segment pairs contribute signed spherical quadrilateral areas divided by $2\pi$. The second implementation uses tensor-product Simpson quadrature with adaptive panel counts. Below 1 Å separation it reuses the exact solid-angle routine. Agreement on fallback pairs therefore provides no independent numerical check. The stored ten-entry run reports zero such pairs. Chain validation checks finiteness and zero-length edges, but does not exclude every nonadjacent self-intersection. A singular crossing deserves a separate validity flag.

Under a reflection the triple product changes sign. Traversing the same curve backward reverses both tangents and preserves writhe. A strand, the midpoint curve and a straight control are different curves. The analytic wrapped example gives +1.665846 turns on the first strand and −0.469149 on its midpoint curve. Both signs reverse under reflection. [The generator](../src/sht/geometry.rs#L182) sets the superhelix pitch sign and local duplex phase sign independently.

The [ten-structure study](../results/wrapped-nucleosome-validation.md) reports mean interior $K$ from 6.04 to 6.21 with all interior planes multipass, against two regions in the matched controls. Its evidence for multiple passes is stronger than its evidence for a physical writhe sign.

| Stored wrapped-minus-control quantity | Mean turns | Reported 95% interval |
|---|---:|---:|
| Open strand Gauss writhe | +0.608511 | [+0.553565, +0.660806] |
| Tangent extension at twice the selected scale | −0.239441 | [−0.279992, −0.200883] |
| Tangent-indicatrix homotopy, 40 steps | −0.341739 | [−0.397518, −0.265879] |
| Archived projected SHT winding | −0.074718 | [−0.139551, −0.037440] |

Sources are the [convention table](../results/wrapped-nucleosome-writhe-convention-summary.csv), [projected table](../results/wrapped-nucleosome-paper-sht-winding-summary.csv) and [closure analysis](../results/closure-decision-matrix.md). The homotopy follows a continuous branch of spherical area along an explicit interpolation. Numerical stability along that path cannot select a unique endpoint closure. The projected table predates the present review and needs regeneration under the current implementation.

## 6. Components, lineages and contour windows

[Lineage tracking](../src/sht/lineage.rs#L136) retains all candidate edges between adjacent retained sections that satisfy both default inequalities

$$
\|c_{i+1}-c_i\|\le 1\ \text{Å}+2\Delta h,\qquad
|\ln(A_{i+1}/A_i)|\le 2.
$$

The area ratio can range from $e^{-2}$ to $e^2$. A node with one incoming and one outgoing edge is a continuation. Multiple accepted successors suggest a split, multiple predecessors a merge, with explicit ambiguous, isolated, birth and death categories. The ranking score is the sum of the two normalized discrepancies. It has no probabilistic calibration.

These are **admissible correspondences**. Two nearby tracks can satisfy both gates without physically touching. For example, at $\Delta h=1$ Å the distance allowance is 3 Å. Two equal-radius 1 Å parallel cylinders 2.5 Å apart remain disconnected, yet each section component is close enough to link to both components at the next height. Graph degree can change while $K$ stays constant. Testing component overlap and geometry between planes would strengthen event interpretation.

**Rerun of a graph edge case.** Use one unit-area component at $x=0$ for height 0 and two at $x=\pm2$ for heights 1 through 5. The default graph has a split followed by two clear five-node chains. [continuation_threads](../src/sht/thread.rs#L98) returned no threads. It blocks the split, then rejects each child as a starting node because the original indegree is one. [unbranched_paths](../src/sht/lineage.rs#L86) emitted 11 singletons. Recompute degrees after excluding branch nodes, or explicitly start a new chain on the first unblocked successor. This affects downstream thread statistics, independently of the raster and raw event counts.

[Contour assignment](../src/sht/contour_slice_assignment.rs#L95) computes $t=(h-h_0)/(h_1-h_0)$ for every segment spanning $h$, preserving the strand and residue indices. A coplanar segment contributes its midpoint. Endpoints are inclusive, so incident segments may both be recorded. A component is a candidate when its centroid is within $\sqrt{A/\pi}+1$ Å of the crossing. This equal-area disk can miss elongated shapes. A tube cap can also cut a plane without its centerline crossing it.

For example, [1IHF](../results/ihf-sht-controls/1IHF/contour-slices.csv) records 41 segment intersections and 31 candidate hits. Its first slice has two intersections and no hits. An apex window groups consecutive sections attaining the global maximum $K$, provided it reaches the requested minimum, normally 3. The per-strand summary spans minimum to maximum segment index. A span can include untouched residues between separate visits. Retain the actual interval lists for analysis.

## 7. The paired-centerline assumption changes both large studies

[The reader](../src/io/mmcif.rs#L623) orders both chains by increasing residue key. [shape-primitives](../src/bin/shape-primitives.rs#L170) and [kink-lineage](../src/bin/kink-lineage.rs#L267) pass those arrays directly to [paired_centerline](../src/sht/kink.rs#L46), which takes

$$
m_i=\tfrac12(a_i+b_i),\qquad 0\le i<\min(N_a,N_b).
$$

This implements the saved protocol literally. It assumes that increasing indices point in corresponding physical directions and that the register starts at zero. For an antiparallel sample with heights $ai$ and $a(N-1-i)$ the midpoint height is **constant**, $a(N-1)/2$. An entire axial span can disappear. The union-of-tubes calculation is unchanged when one input array is reversed, since its unoriented segments stay the same.

[The wrapped analysis](../src/bin/wrapped.rs#L122) compares direct and reversed total pairing distances. Its [orientation table](../results/wrapped-nucleosome-orientation.csv) favors reversal in all ten examples. For 1AOI the summed distances fall from 9,343.14 to 2,146.53 Å. Direction selection alone still leaves offsets, gaps, unequal ends and unpaired bases unresolved.

### Recomputed from the deposited height tables

I matched entries by ID and canonical chain pair. The [assignment CSV](../results/hard-apex-sequence/sequence-sht-assignment-audit.csv) uses requested chain names, so I resolved them through `key_start` and `key_end` in the [joined steps](../results/hard-apex-sequence/sequence-sht-joined-steps.csv). I checked consecutive zero-based residue indices and required equal strand lengths matching the cohort length for the numerical comparison. For each entry I calculated

$$
D_{\rm same}=\sqrt{\frac1N\sum_i(h^a_i-h^b_i)^2},
\quad D_{\rm rev}=\sqrt{\frac1N\sum_i(h^a_i-h^b_{N-1-i})^2}.
$$

| Subset | Matched entries | Equal lengths | Smaller $D_{\rm rev}$ | Median $D_{\rm same}$ → $D_{\rm rev}$ |
|---|---:|---:|---:|---:|
| Kink study, included entries | 1,003 | 578 | 561 / 578 | 37.87 → 4.34 Å |
| Shape study, eligible 10–25 | 737 | 400 | **388 / 400** | **30.90 → 3.72 Å** |
| Shape study, validation only | 370 | 204 | 198 / 204 | 30.83 → 3.75 Å |

These rows overlap. In the shape study, 303 of the 308 equal-length pairs for which both traces were strictly monotone favored reversal. That restricted check avoids the most obvious projection ambiguity. The earlier comparison matching chain names literally covered 222 shape entries, of which 215 favored reversal. Resolving aliases increases coverage.

The axis projections provide strong evidence of a direction mismatch in this subset. They do not establish a unique 3D pairing map, the frequency in the unmatched population, or the change in AUC after a corrected fit.

**Rerun of a sensitivity test.** Starting from `b_dna(12)`, I multiplied only the second strand's $x$ coordinates by 1.01 to avoid a perfectly symmetric degeneracy. Reversing the storage order of that same strand changed smoothed mean curvature from 0.000456 to 0.029050 Å⁻¹ and prominence from 2.29 to 31.17. The same two physical polylines were used in both runs. This is why the chain correspondence needs validation before structural interpretation.

### What the primitive features compute

The code averages the midpoint curve over a centered three-residue neighborhood, shortened at endpoints. With successive displacements $u,v$, [Menger curvature](../src/sht/kink.rs#L64) is

$$
\kappa_i=\frac{2\|u\times v\|}{\|u\|\|v\|\|u+v\|}=\frac{4\,\text{triangle area}}{abc}.
$$

It equals inverse circumradius in Å⁻¹. Degenerate triplets return zero. Prominence is peak curvature divided by the median with a $10^{-12}$ denominator floor. Negligible maxima give 1. A nonzero peak with prominence at least 2 is called a kink. A vanishingly small median can elevate a gentle bend. The peak index is chosen on the smoothed trace, while the event mapper uses the nearest point on the unsmoothed midpoint curve in full 3D.

[The other features](../src/sht/primitives.rs#L36) are population standard deviation of curvature, mean absolute binormal rotation and the norm of the average unit bend direction. The latter projects the outgoing tangent perpendicular to the incoming tangent and averages normalized directions in world coordinates. It is rotation invariant as a scalar, but gives a weak and a strong bend equal weight.

The binormal measure is $\operatorname{mean}\arccos(b_i\cdot b_{i+1})$ in radians, with $b_i$ the normalized cross product of consecutive unit tangents. It is unsigned and has no division by arc length. A planar inflection can flip the binormal. I obtained exactly $\pi$ on the planar points $(0,0),(1,0),(1,1),(2,1)$ at $z=0$. The source comment promising zero on every planar curve is too broad. This statistic also responds to changes of bend direction.

## 8. Statistical evidence

### Kink and lineage association

The [protocol](kink-lineage-study.md) and [report](../results/kink-lineage/report.md) record 5,999 entries, 3,513 retained structures and 1,139 interior merge/split events. The protein label means the file declares a polypeptide. The primary validation subset contains 1,420 protein-labeled structures with a detected peak. Only 100 contributed the 686 events.

The reported estimator counts an event within three residues of the peak and subtracts the average null probability $\min(1,7/n_{\rm interior})$ over events. I recomputed 53/686 = 0.07726 near the peak, expected fraction 0.15095 and effect **−0.07370**. The 5,000-draw structure bootstrap reproduced the 95% interval **[−0.19902, −0.00549]**. The required positive effect was at least +0.10 with lower bound above zero. The result fails that test. The [script](../scripts/kink_lineage_analysis.py#L190) calls its primary simulation a permutation in the report, although it draws independent Bernoulli events under the null. It also implements a separate exploratory circular shift.

**A reproducible unit mismatch.** The [Rust exporter](../src/bin/kink-lineage.rs#L306) calculates both slice and residue boundaries. At [lines 361–365](../src/bin/kink-lineage.rs#L361) it exports slice bounds under `interior_start` and `interior_end`, alongside a correctly computed count of interior residues. The [Python analysis](../scripts/kink_lineage_analysis.py#L126) uses those bounds as residue indices. For a 12-point trace with 100 slices this compares residues against 9–90 instead of 1–10.

I replaced only those two fields in memory with $\lfloor0.1(N-1)\rfloor$ and $\lceil0.9(N-1)\rceil$. The bounds differed in all 3,513 included rows. The original `interior_residues` count equaled the corrected inclusive width in every row.

| Diagnostic | Saved | Recomputed with residue bounds |
|---|---:|---:|
| Peaks inside the residue interior, out of 3,386 | 1,126 | 3,248 |
| Events outside the residue interior, out of 1,139 | 795 | 219 |
| Validation events mapped inside the residue interior | 179 | 548 |
| Boundary-corrected effect | −0.05010 | −0.02237 |
| Interior-mapped event effect | −0.00453 | −0.05273 |
| Long traces with interior peak, effect | −0.06399 | −0.01433 |
| Frozen primary effect | **−0.07370** | **−0.07370** |

The primary uses the count and the original interior **slice** selection, so this correction leaves it unchanged. Correcting the pairing itself would require new coordinate-level measurements. The stored data do not support claiming a biological avoidance effect either.

### Incremental validity of shape features

[The model](../scripts/incremental_validity_analysis.py#L324) standardizes predictors on discovery entries and fits logistic regression by Newton iterations, minimizing summed binary log loss plus $\tfrac12\|\beta\|^2$ with the intercept excluded from the penalty. The first SHA-1 hex digit of the uppercased entry ID splits discovery from validation by parity. The baseline has mean curvature, $\log N$ and $(\log N)^2$. The candidate adds $\log(1+\text{prominence})$, curvature SD, mean binormal angle and bend coherence.

**Full statistical rerun.** Calling `analyze` on the [saved primitive CSV](../results/incremental-validity/shape-primitives.csv) reproduced the complete [summary JSON](../results/incremental-validity/summary.json), including its 5,000 bootstrap draws and 2,000 permutation fits. There were 954 discovery and 984 validation entries, with 781 positive and 203 negative validation labels.

| Model | Validation AUC |
|---|---:|
| Mean curvature only | 0.5046 |
| Length terms only | 0.7840 |
| Baseline | 0.7903 |
| Baseline plus prominence only, exploratory refit | 0.8222 |
| Full candidate without prominence, exploratory refit | 0.8098 |
| Full candidate | **0.8422** |

The full gain is **+0.05194**, paired validation bootstrap 95% interval **[+0.03214, +0.07189]**. Brier score fell from 0.13642 to 0.12321. The study's decision rule passes. Both models use the same validation entries. The bootstrap keeps fitted models fixed, so it does not include training variation.

Three qualifications affect interpretation.

1. **The null matters.** The reported $p=0.01099$ comes from shuffling both discovery and validation labels, then refitting. This destroys the strong length signal too. It tests a global random-label null. To isolate added information, use a conditional null preserving the baseline association, with uncertainty grouped by related structures and sequences where possible.
2. **The gain is concentrated.** The reported change is +0.1024 for lengths 10–15 and −0.1063 for 16–25, with only nine negatives in the longer group. As an exploratory check, I counted only positive-negative pairs of exactly equal length and weighted lengths by their number of comparable pairs. Across 16,382 pairs, conditional AUC rose from 0.5705 to 0.7189. Lengths 10–12 contributed 15,143 pairs. The pair comparisons share entries and cannot be treated as independent draws.
3. **The features and label set the claim.** This is discrimination of polypeptide presence from the indexed geometry in this collection. A gain can be real even if its physical interpretation changes. The model has no $K(h)$, lineage, twist or winding predictor. It cannot demonstrate incremental value of the tube transform, protein contact, force, flexibility or causation.

## 9. Sequence information and thermodynamics

The [sequence module](../src/sht/sequence.rs#L505) obtains bases from labels. Relabeling a trace with different bases leaves its geometric sections unchanged. The model validates A/C/G/T, counts the 16 ordered steps and maps them to ten default reverse-complement parameter classes. For a sequence of length $N$, temperature $T$ in kelvin and sodium concentration $s$ expressed relative to 1 molar, it uses

$$
\begin{aligned}
H &= H_0+\sum_i H_i,\\
S &= S_0+\sum_i S_i+0.368(N-1)\ln s-1.4\,I_{\rm self},\\
G &= H-TS/1000.
\end{aligned}
$$

$H$ is in kcal/mol, $S$ in cal/(mol·K), and the factor 1,000 reconciles their units. Defaults are 310.15 K and 0.050 M with the symmetry correction enabled. The initiation term is $(0.2,-5.7)$. The model is additive over labeled steps. It contains no explicit coordinate-dependent mechanical energy.

**Uncertainty.** Independent per-occurrence terms yield $\mathrm{Var}(G)=\sum_i[\sigma_{H_i}^2+(T\sigma_{S_i}/1000)^2]$ including initiation. These are model assumptions. If the same fitted parameter is shared by $m$ occurrences, its uncertainty can contribute $m^2\sigma^2$ instead of $m\sigma^2$. A full parameter model would use $x^\top\Sigma x$ with parameter counts and covariance. The [replicate module](../src/sht/replicate.rs#L33) correctly computes sample SD with divisor $n-1$. Replicate spread differs from uncertainty in the fitted mean.

**Height mapping.** Residue keys are chain, residue number and insertion code. The [CLI](../src/bin/sequence-sht.rs#L518) validates nearest slice/component provenance, then substitutes the continuously projected residue height for numerical use. Complete steps get density $g_i=\Delta G_i/|h_{i+1}-h_i|$. Thus

$$
G=G_{\rm endpoint}+\sum_i g_i|h_{i+1}-h_i|.
$$

This identity holds for the discrete steps. Linear interpolation between step midpoints does not automatically conserve the same integral. A nearly transverse step makes the denominator small even when its energy is ordinary. The explicit rejection threshold is only $10^{-12}$ Å. Density can therefore exaggerate apparent peaks near projection turning points. Keep energy per step and per contour length beside any energy per axial length.

[Branch interpolation](../src/sht/sequence.rs#L997) breaks runs on missing steps or direction changes and returns every eligible branch at a requested height. The [stored audit](../results/sequence-branch-audit/sequence-branch-audit.md) reports up to 9–10 candidate branches per slice in three nucleosomes. The uncertainty on a linearly interpolated value uses squared interpolation weights and a squared slope-times-height-error term. The CLI uses half the transverse cell size as a height SD. That is a heuristic. A transverse pixel size does not determine axial coordinate error.

**Two reproducible export problems.**

- The current [branch header](../src/bin/sequence-sht.rs#L113) declares 14 columns. The [row writer](../src/bin/sequence-sht.rs#L673) appends $K$ twice. A fresh synthetic run produced 16 fields on every data row. [The Python test](../scripts/test_sequence_branches.py) reads an older saved CSV, so it cannot catch this regression.
- Descending branches are sorted by height to interpolate. The code takes the lower-height step's start and the higher-height step's end, while the reported sequence indices are sorted in sequence order. For two descending steps those sources both point to the shared intermediate residue. In the [archived branch file](../results/sequence-branch-audit/sequence-sht-slice-branches.csv), 1,104 of 1,114 descending interpolated rows disagreed with the outer endpoint slice IDs in the [joined steps](../results/sequence-branch-audit/sequence-sht-joined-steps.csv). All 1,058 increasing rows agreed. For 1B94 chain D, steps 8–9 have outer slices 6 and 1, but the branch row gives 3 and 3. This affects traceability even when the scalar interpolation is correct.

### Calibration rerun

I reran [the calibration](../src/bin/sequence-sht.rs#L834) on all five included benchmark tables using a small synthetic duplex for the separate geometry stage. Each affine correction is trained on the other four folds of a row-index-modulo-five split. Raw scores use the same fixed published-style parameter table throughout. Error units are kcal/mol.

| Table | Rows | Raw MAE | Raw RMSE | Affine test MAE | Raw parameter interval coverage |
|---|---:|---:|---:|---:|---:|
| [SantaLucia](../results/sequence-energy-calibration-summary.csv) | 40 | 0.3395 | 0.4549 | 0.3679 | 100% |
| [Sugimoto](../results/sugimoto1996-calibration/sequence-energy-calibration-summary.csv) | 49 | 0.2899 | 0.3824 | 0.3086 | 100% |
| [Delta-melt](../results/delta-melt-calibration/sequence-energy-calibration-summary.csv) | 10 | 0.6962 | 0.9583 | 0.9393 | 90% |
| [Fish DSC](../results/fish2007-audit/sequence-energy-calibration-summary.csv) | 10 | 5.6631 | 7.3017 | 3.4360 | 40% |
| [Array Melt hairpins](../results/arraymelt2025-audit/sequence-energy-calibration-summary.csv) | 26 | 23.6058 | 25.3245 | 0.3512 | 0% |

The benchmark numbers agree with the stored summaries. The first summary uses an older column layout. The raw replicate reducer also reproduced the ten-row delta-melt table from 32 raw rows. The affine calibration worsens three panels. A fitted offset or scale can remove a large systematic error within a hairpin panel without validating the duplex thermodynamics for hairpins. These tests evaluate sequence energies independently of SHT geometry.

## 10. Superhelical positions and external validation

The [intrinsic-curvature baseline](../src/sht/plectoneme.rs#L258) builds a relaxed path by composing 4×4 transforms from dinucleotide direction, wedge and twist parameters. Defaults use a 3.39 Å rise, 10-base tangent span and windows of 40 to 120 bases in steps of 8. It uses $\arcsin\|t_L\times t_R\|$, which folds supplementary angles together. A rotated covariance supplies directional variances for the bending score. Eight Boltzmann directions are combined in log space.

The [implementation](../src/sht/plectoneme.rs#L303) accumulates $\log\sum_w\sum_j \exp(s_{wj})$ across available windows and directions, plus the optional log end correction. A comment calls this a mean log weight. The distinction matters near ends where fewer windows are available. The optional 5% envelope scales output magnitudes. It is a sensitivity convention, with no fitted frequentist coverage.

The separate [contour scorer](../scripts/contour_score.py) maps intervals through explicit base-position tables and averages excess section counts $\max(K-2,0)$ in bins. The [external evaluator](../scripts/plectoneme_benchmark.py#L293) holds out by sequence hash, checks controls and trajectory provenance, and compares construct-level rank correlation, localization error and enrichment. The decision uses the lower bootstrap bound of the mean Spearman difference. Before using it, require enough independent held-out sequence groups. A single held-out construct gives a degenerate bootstrap, and duplicated sequences under different identifiers should remain clustered in the resampling.

The [stored structural sweep](../results/paper-dataset-validation.md) completed 1,005 of 1,008 selected entries. This is a completion rate. Only 9 of 10 in a small separate, 12-slice refinement sample passed the provisional criteria. The [apex analysis](../results/hard-superhelical-apex.md) reports 355 multipass entries but just two passing its opposite-monotone ordering rule among those 355. The [external evaluation](../results/external-plectoneme-benchmark/benchmark-status.md) has zero validated measured-density rows. These counts do not establish a sequence-dependent apex law.

## 11. Protein analyses

### Geometry and secondary structure

[Backbone sections](../src/sht/backbone.rs#L126) reuse the tube union. For a single Cα chain the same trace is passed twice, which is equivalent under a union. A compact fold can generate many crossings regardless of local secondary structure. [Thread phase](../src/sht/thread.rs#L198) fits slope and $R^2$ to an unwrapped per-component half-angle. Its gates include at least four nodes, absolute slope at least 0.05 turns/Å, $R^2\ge0.90$ and span at least 0.75 turns. The alternative orbit fit adds a 1 Å minimum radius. Cross-density matching uses height interval overlap, which alone cannot identify separate simultaneous threads.

The per-component angle still uses **raw** moments, so it can follow centroid motion about the coordinate origin. The circle fit also has a numerical origin dependency. I fitted 12 equally spaced points on a radius-2 circle. [fit_orbit](../src/sht/thread.rs#L263) recovered radius 2 at the origin and rejected the same circle translated 100 Å along $x$ as degenerate. Centering and scaling before the normal equations would protect the fit.

[Residual twist](../src/sht/geometry.rs#L424) uses a different geometric construction. Smooth the trace, estimate tangents, transport a normal by the smallest rotation between successive tangents, and measure the radial residual angle in that moving frame. The median unwrapped increment divided by $2\pi$ gives turns per residue. A separate least-squares fit supplies $R^2$. Default windows contain 13 residues with seven-residue smoothing. Thresholds are 0.15 turns per residue in absolute value and $R^2\ge0.85$. [DSSP scoring](../src/sht/eval.rs#L72) compares overlapping-window calls with supplied residue ranges.

**Rerun from local coordinates.** At the default protein settings the residual CSVs reproduced exactly.

| Protein | Maximum $K$ | Helical residual windows |
|---|---:|---:|
| 2ZTA, A+B | 2 | 19/19 on each chain |
| 1MBN, A | 12 | 104/141 |
| 1TEN, A | 9 | 10/77 |

The [short-window study](../ToDo.md#L879) reports that 9-residue windows recovered six of six 9–12 residue helices, compared with two of six for 13-residue windows, at the cost of extra sheet calls on GFP. The small counts warrant caution about a universal length threshold.

### Protein model comparison

[The decoy score](../shtdna-decoy/src/lib.rs) is $d=|f_{\rm model}-f_{\rm native}|$, where $f$ is the fraction of windows classified as helical. Spearman correlation uses average ranks for ties and resamples matched distance and TM-score pairs. I reran the pooled [six-target comparison](../results/decoy-benchmark/decoy-benchmark.md) on 600 models and reproduced $\rho=-0.2976$ with 95% interval $[-0.3694,-0.2242]$.

Only T1024, T1026 and T1027 had individually negative intervals excluding zero. T1025 had a positive interval. T1038 and T1049 were inconclusive. The folder also contains T1056 and T1067 outputs outside the 600-model pool. Models from the same target share a native reference. A model-level bootstrap estimates variation in that pool and gives limited information about a new fold. Keep target-specific results and consider a target-level analysis. A scalar helical fraction also cannot localize a wrong helix or distinguish different folds having the same fraction.

### Interfaces and supervised function

[Interface features](../src/sht/protein.rs#L105) report nearest distance, atom counts within 4 Å, a contact fraction, a 64-direction probe-accessibility proxy and an element-weighted inverse-distance sum within 12 Å. The neighbor count averages a protein-protein statistic over the whole selection and is identical for every DNA nucleotide. For $D$ nucleotides and $P$ protein atoms it is recomputed in $O(DP^2)$ time. Cache it once if the global meaning is intended, or define an explicitly local neighborhood.

[The function report](../results/function-nucleosome-ablation.csv) reproduced byte-for-byte. Each sequence-only variant had 0/4 correct on the group holdout and 4/8 on external replication at the 0.5 threshold. SHT geometry and protein-interface predictions were unevaluable. Neither binding affinity nor a biological function predictor is established here.

## 12. Reproducibility and engineering findings

### Fresh fixture outputs versus saved values

I ran the current [geometry-fixtures binary](../src/bin/geometry-fixtures.rs#L193) with an isolated working directory under `target/tmp/` so it could not overwrite [the existing table](../results/geometric-shape-observables.csv). These are the fine PCA results at 64 slices and 0.125 Å. The maximum $K$ is for the middle half of sections. It agreed across versions, as did the reported fine mean $K$ and multipass fractions.

| Fixture | Interior max $K$ | Saved twist | Rerun twist | Saved winding | Rerun winding |
|---|---:|---:|---:|---:|---:|
| B-like | 2 | +5.962806 | +5.962809 | 0 | 0 |
| A-like | 2 | +5.697962 | +5.697962 | 0 | 0 |
| Z-like | 2 | −5.212724 | −5.212724 | 0 | 0 |
| Plectoneme-like | 10 | −0.482502 | −0.179222 | −0.016428 | −1.002635 |
| Wrapped | 9 | −0.007521 | +0.697984 | −0.008967 | −1.167857 |
| Kinked | 2 | −0.063148 | +3.578464 | −0.059663 | +1.450525 |

This is too large to attribute to rounding. There is direct evidence of an earlier raw-moment convention in the [IHF exports](../results/ihf-sht-controls/ihf-sht-control-panel.md). Recomputing `psi_rad` from raw moments matched all three slice files within $5\times10^{-10}$ radians. Applying the current central formula instead changes some phases by over 2 radians. The stored [1IHF slice table](../results/ihf-sht-controls/1IHF/slices.csv) labels the cell size 0.125 Å while the panel summary says 0.50 Å. Its [summary CSV](../results/ihf-sht-controls/ihf-sht-control-summary.csv) has 19 header fields and 20 fields per data row because author chain pairs contain unquoted commas. These facts establish version and provenance problems. The exact cause of every historical difference cannot be reconstructed from this snapshot.

[The older tube protocol](tube-sections.md) describes hard slabs, single-linkage clustering and greedy matching. The running code evaluates the union of thickened segments and retains multiple admissible edges. The CLI usage text also omits `centered-anisotropy`, although the parser accepts it. Historical handedness and Gaussian results should be explicitly separated from current validation. Even the fixture field `raw_fine_twist_turns` currently means central twist on a raw-selected axis run at 0.25 Å, while the fine PCA run uses 0.125 Å.

### Additional tests that exposed gaps

| Area | Controlled observation | Consequence |
|---|---|---|
| [Trajectory ingestion](../src/io/mmcif.rs#L497) | I supplied three mmCIF models with valid C4′ labels and an invalid coordinate in model 2. The [adapter](../src/io/trajectory.rs#L78) succeeded with models 1 and 3. | The ensemble reader silently continues on selection errors. Compare declared and accepted model IDs and propagate errors including the model ID. |
| [Rigid alignment](../src/geom/align.rs#L99) | For the points $\pm(1,0,0),\pm(0,2,0),\pm(0,0,3)$ rotated 180° around $z$, the solver returned the identity and residual RMSD 2.581989 Å. The exact residual is zero. | Quaternion power iteration starts at the identity quaternion, orthogonal to the solution here. Solve the symmetric eigenproblem for the largest algebraic eigenvalue and verify residuals. This utility is separate from the PCA slicer. |
| [Branch tracking](../src/sht/thread.rs#L98) | Two unambiguous runs downstream of an initial split were lost. | Test split, merge and resumed paths as well as event counts. |
| [Benchmark judgment](../scripts/plectoneme_benchmark.py#L390) | An allowed split can have just one test construct. Bootstrap means are then identical on every resample. | Require adequate independent groups and handle constant rank inputs explicitly before a positive verdict. |

### Cost

For $S$ planes, $G$ grid cells per projected bounding box and $E$ total segments, the present worst-case distance search costs $O(SGE)$. Flood filling costs $O(SG)$, with $O(G)$ temporary memory per section plus stored output. Halving $d$ approximately quadruples $G$. The two-million-cell guard applies to each section. A large projected box can stop an axis search even if the desired direction is inexpensive. Bucket segments by padded height range, restrict rasterization to projected segment boxes and reuse buffers. Check that accelerated membership and connectivity match the reference exactly.

Pairwise lineage comparison costs $O(\sum_i K_iK_{i+1})$. The exact polygonal writhe calculation is quadratic in edge count. Simpson quadrature adds roughly the square of its per-axis panel count to the cost per pair. These costs make it valuable to resolve numerical validity on small fixtures before a large study.

## 13. What to address first

1. **Establish strand correspondence.** Save direction, register, gaps, unmatched ends and pairing confidence. Require known-pair fixtures to recover the same curve under file-order changes. Recompute the two studies with the existing data splits unchanged and report old and new estimates side by side.
2. **Separate three sources of numerical uncertainty.** Refine transverse cell size, refine the number of height samples and independently repeat axis selection. Report phase reliability, principal-axis eigenvalue gap, valid coverage and sensitivity to tube radius. Include the ten-turn wrong-sign example as a regression test.
3. **Correct unit and export errors.** Give slice and residue bounds distinct columns, make branch endpoints follow sequence order, reconcile header widths, reject silent frame loss and test actual CLI outputs in temporary directories.
4. **Version every result.** Record source digest, input digest, sampling parameters, moment basis, winding reference, pairing rule and analysis version. Regenerate fixture tables and preserve the original studies as dated evidence.
5. **Test the contribution of SHT itself.** On independently grouped structures compare length, corrected centerline features and those same features plus section and lineage descriptors. Preserve conditional baseline signal in the statistical null. Evaluate physical interpretation only against appropriate measured labels and matched controls.

The first two actions determine whether the geometry being summarized corresponds to the intended object. Additional samples or tighter confidence intervals cannot fix an incorrect pairing or an aliased angle.

## Appendix — checks that stay inside this folder

Run from `shtdna-core/`. I used the locked offline Rust workspace. **218 Rust tests and 50 Python tests passed.** Clippy with warnings denied and the formatting check also passed. The two crate documentation test runs contained zero tests. These checks establish the behavior covered by the suites. The counterexamples above were additional probes and do not change the test suite.

```bash
cargo test --offline --locked --workspace --all-targets --release
cargo clippy --offline --locked --workspace --all-targets -- -D warnings
cargo fmt --all --check
python3 -B -m pytest -q -p no:cacheprovider scripts
cargo build --offline --locked --release --bin analyze --bin geometry-fixtures
mkdir -p target/tmp
audit=$(mktemp -d target/tmp/fixture-review-XXXXXX)
(cd "$audit" && ../../release/geometry-fixtures)
diff -u results/geometric-shape-observables.csv "$audit/results/geometric-shape-observables.csv"
```

The final comparison is expected to show differences for this snapshot. The following independent check uses only the saved cohort and projection files. It does not modify them.

```python
from collections import defaultdict
from csv import DictReader
from math import ceil, floor, sqrt
from statistics import median
import sys

sys.path.insert(0, "scripts")
import incremental_validity_analysis as iv

def read(name):
    with open("results/" + name + ".csv", newline="") as handle:
        return list(DictReader(handle))

cohort = {r["entry_id"]: r for r in read("kink-lineage/cohort-structures")
          if r["status"] == "ok"}
events = read("kink-lineage/cohort-events")
features = read("incremental-validity/shape-primitives")
eligible = {r["entry_id"] for r in features if r["status"] == "ok"
            and iv.in_window(r) and iv.finite_row(iv.feature_row(r))}

def bounds(row):
    last = int(row["paired_residues"]) - 1
    return floor(0.1 * last), ceil(0.9 * last)

def inside(entry, index):
    lo, hi = bounds(cohort[entry])
    return lo <= int(index) <= hi

print("Peaks inside", sum(inside(e, r["kink_residue"]) for e, r in cohort.items()
                          if iv.truth(r["kink_present"])))
print("Events outside", sum(not inside(r["entry_id"], r["event_residue"])
                            for r in events))

aliases = defaultdict(set)
for row in read("hard-apex-sequence/sequence-sht-joined-steps"):
    for key in ("key_start", "key_end"):
        aliases[row["entry"], row["chain"]].add(row[key].split(":")[0])
assert all(len(names) == 1 for names in aliases.values())

heights = defaultdict(lambda: defaultdict(list))
for row in read("hard-apex-sequence/sequence-sht-assignment-audit"):
    key = row["entry"], row["chain"]
    if key not in aliases:
        continue
    chain = next(iter(aliases[key]))
    trace = heights[row["entry"]][chain]
    assert len(trace) == int(row["residue_index"])
    trace.append(float(row["projected_height_angstrom"]))

def rms(a, b):
    return sqrt(sum((x-y)**2 for x, y in zip(a, b)) / len(a))

pairs = []
for entry in eligible & cohort.keys() & heights.keys():
    traces = heights[entry]
    if set(traces) != set(cohort[entry]["chains"].split(":")):
        continue
    a, b = traces.values()
    if len(a) == len(b) == int(cohort[entry]["paired_residues"]):
        pairs.append((rms(a, b), rms(a, b[::-1])))
print("Reversal favored", sum(x > y for x, y in pairs), "of", len(pairs))
print("Medians", median(x for x, y in pairs), median(y for x, y in pairs))
# The full saved-feature statistical rerun includes 2,000 permutations.
# print(iv.analyze(features)["primary"])
```

The final check generates the same point arrays as [the integration fixture](../tests/paper_ground_truth.rs#L20) in a temporary mmCIF file. All base labels are placeholders because this check uses only the geometry. I verified that this CLI run reproduces the four twist values and convergence decisions from the Rust API in section 4.

```python
from pathlib import Path
from math import cos, sin, tau, pi
from tempfile import TemporaryDirectory
import subprocess

fields = ("group_PDB id label_atom_id label_comp_id label_asym_id "
          "pdbx_PDB_model_num Cartn_x Cartn_y Cartn_z auth_seq_id")
with TemporaryDirectory(dir="target/tmp") as directory:
    path = Path(directory) / "ideal.cif"
    for n, slices in [(22, 8), (22, 32), (22, 100), (106, 32)]:
        lines = ["data_ideal", "loop_"] + ["_atom_site." + v for v in fields.split()]
        for strand, chain in enumerate("AB"):
            for j in range(n):
                a = j / 10.5 * tau + strand * pi
                x, y, z = 7 * cos(a), 7 * sin(a), 3.4 * j
                lines.append(f"""ATOM {strand*n+j+1} "C4'" DA {chain} 1 {x} {y} {z} {j+1}""")
        path.write_text("\n".join(lines) + "\n#\n")
        run = subprocess.run(["target/release/analyze", str(path), "--slices", str(slices),
                              "--check-convergence", "2"], text=True,
                             capture_output=True, check=True)
        values = dict(line.split("\t", 1) for line in run.stdout.splitlines())
        print(n, slices, values["twist_turns"], values["convergence_twist_delta_turns"],
              values["convergence_passes"])
```
