# What survived the manuscript and coordinate checks

**17 December 2026 · Supplement to the [original code review](mathematical-review.md)**

The priority is to establish which residues correspond across the two strands, then repeat the shape analyses under a versioned pairing rule. The section geometry is useful as a descriptor at a specified resolution. Reconstructing arbitrary multi-strand geometry from its aggregate moments is mathematically impossible under the stated conditions. The local supercoiling interpretation also needs independent evidence.

[Coordinate checks](#1-coordinate-provenance-and-reproduction) · [Pairing](#2-what-strand-order-changes) · [Twist](#3-what-a-turn-means-in-these-files) · [Theorems](#4-which-mathematical-claims-hold) · [Supercoiling](#5-winding-and-local-supercoiling) · [Priorities](#6-what-to-do-next) · [Reproduction commands](../results/source-verification/README.md)

## 1. Coordinate provenance and reproduction

I checked the six PDFs against rendered pages and fresh text extraction, read the original filtering logic, compared metadata with actual filenames and regenerated measurements from the local mmCIF files. This is a local replication. I did not fetch a different archive release, repeat the original collection search or recluster the raw sequences. [Source hashes](../results/source-verification/sources.sha256) and [all coordinate hashes](../results/source-verification/coordinates.sha256) identify the inputs used.

| Population | Count | Meaning |
|---|---:|---|
| [Metadata](../../PDB/dataset/hard_dataset/metadata.json) | 6,000 | The download list |
| [Available CIF files](../../PDB/dataset/hard_dataset/structures/) | 5,999 | Only 8VO0 is absent. The [download log](../../PDB/dataset/hard_dataset/download_log.txt) marks it FAIL. |
| [Nonredundant list](../../PDB/dataset/hard_dataset/nonredundant_metadata.json) | 1,813 | All present |
| [Curated chain pairs](../../PDB/dataset/hard_dataset/curated_nonredundant_duplex_metadata.json) | 1,008 | All present. Requested pairs agree with the archived cohort. |
| Successful curated DNA profiles | 1,005 | All four grids completed for each of these |
| Automatic kink analysis | 3,513 | From the 5,999-file scan, with 2,486 skips |
| Automatic primitive analysis | 3,235 | From the same scan, with 2,764 skips |
| Classifier window | 1,938 | 10–25 paired positions, 954 discovery and 984 validation |

The 1,008 records are a separate cohort. The [selection script](../../PDB/dataset/create_nonredundant_set.py) clusters chain sequences at a configured 90% threshold and selects representatives by resolution. The [duplex filter](../../PDB/dataset/filter_and_prepare.py) requires exactly two chains with at least 90% accepted residue names and at least ten standard residues each. It accepts A, C and G alongside DA, DC and DG. It does not test complementarity, gaps, physical pairing or antiparallel order. The larger automatic scans use the full directory and their own selection rules.

The [three reader exclusions](../results/source-verification/curated-exclusions.tsv) are justified. In the original polymer declarations, chain R of [8PVV](../../PDB/dataset/hard_dataset/structures/8PVV.cif), B of [7XLT](../../PDB/dataset/hard_dataset/structures/7XLT.cif) and R of [8U9X](../../PDB/dataset/hard_dataset/structures/8U9X.cif) are polyribonucleotides. These are mixed requested pairs. The historical 103 alias collisions are distinct from these three current exclusions.

### Reproduction by output

| Output | Finding |
|---|---|
| [Shape features](../results/source-verification/shape-primitives.csv) | All 5,999 rows including skips match the archive byte for byte with the release binary. |
| [Kink structures](../results/source-verification/cohort-structures.csv) and [events](../results/source-verification/cohort-events.csv) | All 5,999 structure rows and 1,139 event rows match byte for byte. |
| [Sequence analysis](../results/hard-apex-sequence/) | All six archived tables match byte for byte, including 53,718 assignment rows and 103,416 joined-step rows. The fresh branch export has 141,592 rows and no counterpart in that directory. |
| Ten wrapped structures | 26 of 28 archived tables match exactly. Only the winding values and their summary differ. The unmodified release executable and the accelerated copy agree on all 28 refreshed tables. |
| 7XX6 linker audit | All five archived CSVs match exactly. |
| [Curated apex analysis](../results/source-verification/hard-apex-geometric.csv) | All retained slice counts, maximum and mean component counts, sequence orientations and multipass fractions agree. Peak absolute twist and winding densities differ on every successful row. The selected apex slice changes on 89 rows. |

[Comparison ledger](../results/source-verification/comparisons.csv) gives SHA-256 digests. The [audit code](../results/source-verification/prepare.py) worked on an isolated source copy. It limits segment distance tests to a padded rectangle, preserving raster points, the inclusion predicate, connectivity and summation order. It also records an alternative midpoint path. I checked the accelerated calculation against the release executable on five kink cases and all ten wrapped cases. The full kink, curated, linker and sequence scans used the accelerated copy. Production sources and historical outputs were left intact. Agreement with an older file establishes reproducibility of those numbers. It cannot establish physical accuracy or the historical revision that produced them.

### The apex result remains inconclusive

At 32 slices and 0.50 Å cells, 355 profiles have a section with more than two components. Only two of these also have opposite monotone projected chain orders. The [current reducer](../scripts/hard_apex_cohort.py#L253) averages the within-entry rank correlation of absolute projected winding density with negative model energy. That mean changes from [0.2148](../results/hard-apex-bootstrap.csv) to [0.5780](../results/source-verification/hard-apex-bootstrap.csv). For 1A1F and 5F8A the new individual correlations are 0.4466 and 0.7094. Each has exactly one three-component slice. Resampling two entries only yields the two individual values and their midpoint. A positive interval here gives little information about generalization.

## 2. What strand order changes

The [baseline midpoint](../src/sht/kink.rs#L48) is $(a_i+b_i)/2$, with $n$ set to the shorter strand length. Following the direction test already used in the [wrapped study](../src/bin/wrapped.rs#L122), I compared

$
D_+=\frac1n\sum_{i=0}^{n-1}\|a_i-b_i\|,\qquad
D_-=\frac1n\sum_{i=0}^{n-1}\|a_i-b_{n-1-i}\|.
$

I retained the smaller-distance ordering after truncating both traces to $n$, keeping direct order on ties. I then recomputed the midpoints, three-position smoothing, Menger curvature, kink peaks, primitive features and nearest midpoint for each lineage event. The two original tubes, PCA, lineage graph and event selection stayed fixed. This is a **sensitivity analysis**. Minimizing distance guarantees a nonincreasing distance. It cannot validate a register, repair gaps, recover displaced termini or identify which nucleotides are paired.

| Group | Entries | Prefer reversal | Indexed kinks | Distance-selected kinks | Calls changed |
|---|---:|---:|---:|---:|---:|
| All evaluable structures | 3,513 | 3,293 | 3,386 | 1,225 | 2,185 |
| Equal trace lengths | 2,013 | 1,901 | 1,933 | 442 | 1,503 |
| Classifier window | 1,938 | 1,847 | 1,920 | 675 | 1,247 |
| Sequence consistency control within that window | 488 | 483 | 485 | 31 | 454 |

The median entry-level mean separation changes from 29.45 to 15.36 Å. There are 2,173 lost calls and 12 new ones. [Per-entry results](../results/source-verification/direction.csv) · [Sensitivity estimates](../results/source-verification/sensitivity.json)

**An independent check on the direction choice.** Among the 1,938 entries, 993 have equally long traces with canonical DA, DC, DG and DT residue types. I used a stricter subset of 488 with consecutive numeric residue identifiers and complete complementarity only when the second chain is read in reverse. This rule uses no distance or kink information. The distance test independently selects reversal in 483 of 488. The subset still cannot certify individual contacts. On 1BNA, 0 of 12 positions are complementary in indexed order, 12 of 12 after reversal. Mean separation falls from 23.82 to 14.61 Å and the maximum-to-median curvature ratio falls from 26.09 to 1.25, crossing the fixed kink threshold of 2. [Control code](../results/source-verification/controls.rs) · [Control membership](../results/source-verification/controls.csv)

**I inspected the five direction disagreements in the original atom records.** In [3HQG](../../PDB/dataset/hard_dataset/structures/3HQG.cif), [5UA2](../../PDB/dataset/hard_dataset/structures/5UA2.cif) and [8EB5](../../PDB/dataset/hard_dataset/structures/8EB5.cif), all selected C4′ atoms on label chains B and C carry alternate-location identifiers A and B respectively, each at occupancy 0.50. For 5UA2 the two indexed traces are just 0.077 Å apart on average. These pairs need conformer and assembly review before treating the chains as simultaneous strands. [1FHY](../../PDB/dataset/hard_dataset/structures/1FHY.cif) and [2B2B](../../PDB/dataset/hard_dataset/structures/2B2B.cif) are cross-linked structures with two assembly operators. The direct and reversed distances differ by less than 0.73 Å in each case. These observations flag ambiguity and do not resolve the physical pairing.

### Kinks and lineage events

The protein-positive validation subset requires a detected kink. Thus changing the midpoint path affects both membership and event coordinates. The primary effect is the observed fraction of events within three positions of the kink less the event-weighted mean of $\min(1,7/n_{\rm interior})$. I reused the [original reducer](../scripts/kink_lineage_analysis.py#L215) and its 5,000 structure bootstrap draws, seed 20261204.

| Ordering | Eligible structures | With events | Near / events | Null fraction | Effect and 95% interval |
|---|---:|---:|---:|---:|---:|
| Indexed | 1,420 | 100 | 53 / 686 | 0.1510 | −0.0737 [−0.1990, −0.0055] |
| Distance-selected | 544 | 47 | 75 / 504 | 0.1797 | −0.0308 [−0.2202, +0.2611] |

Among the 540 entries eligible both ways, 47 contribute the same 504 events. Near counts change from 49 to 75. Neither analysis establishes the specified positive enrichment. The second interval is too wide to exclude a meaningful effect. [Reassigned event rows](../results/source-verification/oriented-events.csv)

There is a separate index-unit defect. The [exporter](../src/bin/kink-lineage.rs#L361) writes slice boundaries alongside a residue count. Comparing event residue indices to these slice limits classifies 795 of 1,139 events as outside. Using the actual residue bounds gives 219. This affects the post hoc boundary diagnostics. The primary null above uses the correct count.

### Incremental predictive value

I refitted the [same logistic regressions](../scripts/incremental_validity_analysis.py#L300) under both orderings. The baseline uses mean curvature, log length and squared log length. The expanded model adds transformed peak prominence, curvature variation, absolute torsion and bending-direction coherence. The entry split, discovery-only scaling, penalty, labels and 984 validation IDs are unchanged. The target is polypeptide presence anywhere in the entry. No tube-section predictor enters either model.

| Ordering | Baseline AUC | Expanded AUC | Gain | Paired 95% interval for gain |
|---|---:|---:|---:|---:|
| Indexed | 0.79025 | 0.84219 | +0.05194 | [+0.03214, +0.07189] |
| Distance-selected | 0.78627 | 0.80098 | +0.01472 | [−0.00416, +0.03367] |

Using the same 5,000 validation resamples for all four scores, the change in gain is **−0.03723** with a paired 95% interval **[−0.06054, −0.01391]**. The alternative gain falls below the study's 0.03 minimum and its interval includes zero. Refitting on equal-length traces alone gives gains of +0.03095 and +0.01010 respectively, with 491 discovery and 519 validation entries.

**Sequence overlap.** The 1,938 entries contain 1,472 distinct unordered pairs of observed residue-component strings, retaining order within each strand. For 268 of 984 validation entries the same pair occurs in discovery. This measures exact matches among observed traces. Related sequences can still differ because of gaps, modified residues and chain definitions. Restricting evaluation to the other 716 entries, with the same 954 training entries, gives gains of **+0.02479** for indexed midpoints and **−0.00299** after direction selection. This subset contains 607 protein-positive and 109 protein-negative entries. It has a different composition. The comparison does not isolate a causal effect of sequence overlap.

The archived result is reproducible under its original [frozen definition](incremental-validity-study.md). These later comparisons are exploratory, use the same validation data and do not provide independent confirmation. The intervals condition on fitted models and resample entries, without grouping related structures. I did not conduct an additional permutation-based confirmatory test.

## 3. What a turn means in these files

[Helix manuscript](../../SHT_DNA/HelixDNA_SHT.pdf), pp. 2–4 and 10–12, defines raw second moments $Q=\int_S xx^\top\,dA$ with first moment $M$ and centroid $c=M/A$. In a fixed section frame, write

$$
z(Q)=Q_{xx}-Q_{yy}+2iQ_{xy},\qquad
\psi=\arg z,\qquad
\rho_{\rm tw}^{(h)}=\frac{1}{4\pi}\frac{d}{dh}\operatorname{unwrap}(\psi).
$$

The factor of four is correct. A rotating unoriented line returns to itself after $\pi$, so the complex anisotropy rotates at twice its physical angle. [The code](../src/sht/twist.rs#L69) unwraps before halving. It keeps the raw result and uses $J=Q-Acc^\top$ for the reported twist in [helical.rs](../src/sht/helical.rs#L298). Translating by a transverse vector $t$ gives

$$
Q'=Q+tM^\top+Mt^\top+Att^\top,\qquad
J'=J,\qquad z(Q)=z(J)+A(c_x+ic_y)^2.
$$

The raw phase can follow the location of the section relative to the origin. Even the eigenvalues of raw $Q$ can change, contrary to §5.1. Centering removes the translation term analytically. Both phases become ill-conditioned near zero anisotropy.

### A translation test on deposited 1BNA

I moved the same [B-DNA dodecamer](../../PDB/dataset/hard_dataset/structures/1BNA.cif) in its transverse plane, froze the PCA axis and kept every other setting fixed. “Centered placement” translates the mean of the slice centroids to the origin. It is one global translation, distinct from centering each moment separately. All areas and component counts stayed unchanged across the placements within each grid.

| Requested slices / cell size | Raw turns, deposited → centered placement | Central turns, deposited → centered placement | Central turns after 100 Å offset |
|---|---:|---:|---:|
| 32 / 0.50 Å | −0.01572 → 1.66573 | 0.96101 → 0.96101 | 0.96101 |
| 100 / 0.125 Å | −0.01697 → 1.66723 | 0.74883 → 0.68718 | 0.69400 |
| 100 / 0.0625 Å | −0.01700 → 1.66768 | 0.80043 → 0.80043 | 0.80043 |

[Stock-library test](../results/source-verification/origin.rs) · [All values](../results/source-verification/origin.csv)

The middle row shows a second failure. At the last slice the relative eigenvalue gap $|z(J)|/\operatorname{tr}J$ is only $4.15\times10^{-12}$ in the deposited position. A nearly round cap supplies essentially no directional information. Small numerical differences in subtracting moments can move its angle. On a complete uniform grid, the current finite differences and trapezoid rule telescope to $(\psi_{\rm last}-\psi_{\rm first})/(4\pi)$ for unwrapped phase. Consequently a single bad endpoint can alter the whole result. The ordinary release convergence test for 100 slices from 0.125 to 0.0625 Å failed despite zero count mismatches. Its maximum area change was 7.07% and twist moved by 0.05160 turns.

### Sensitivity across all 1,005 profiles

The [four-grid sweep](../results/source-verification/curated.csv) uses the same curated chain pairs, PCA, 1 Å tubes and a common set of successful structures. At the [historical audit settings](../results/paper-dataset-validation.md) of 32 slices and 0.50 Å, the manuscript formula gives mean **0.05934** turns and range **[−0.92281, 2.32896]**. The reported central formula gives mean **1.40567** and range **[−2.39171, 5.32367]**. Median absolute difference is **1.29482** turns, with **870/1,005** over half a turn. Neither current mean matches the earlier note's 0.030469. The current mean node count is 65.787, versus 143.819 in that note. The records establish a mismatch but do not identify the old code path.

| Perturbation from 32 / 0.50 Å | Median absolute central twist change | Over 0.5 turn | Over 1 turn | Changed maximum K | Changed multipass status |
|---|---:|---:|---:|---:|---:|
| 64 slices | 0.19879 | 200 | 54 | 193 | 63 |
| 128 slices | 0.24371 | 249 | 76 | 230 | 95 |
| 0.25 Å cells, still 32 slices | 0.02752 | 103 | 9 | 43 | 10 |

The [summary](../results/source-verification/geometry.json) also shows 190 changes over half a turn between 64 and 128 slices. Among 974 entries with no dropped slices at either 32 or 128, 243 still move over half a turn. These are sensitivity counts. They do not label one grid as ground truth. Denser sampling both shifts endpoint centers and resolves additional contacts and phase rotations. A radial grid check alone cannot test axial sampling, a phase branch or the validity of the axis. For a constant pitch $P$, unambiguous adjacent doubled phase requires $4\pi\Delta h/P<\pi$, i.e. $\Delta h<P/4$. This is a necessary sampling precaution for the simple model, insufficient near vanishing anisotropy or mixed branches.

## 4. Which mathematical claims hold

### One-dimensional inversion

| Source and relevant pages | Check against [sht1d.rs](../src/sht1d.rs) |
|---|---|
| [Draft](../../SHT_DNA/SHT_Draft.pdf), pp. 1, 7–9 | The single-valley argument works under the stated coercivity, monotonicity and regularity conditions after matching the height origins. |
| [V1](../../SHT_DNA/SHT_V1.pdf), §§3–4 | The implemented area and first-moment derivatives recover the endpoints of one cap. Multiple intervals require separate component information. |
| [V2](../../SHT_DNA/SHT_V2.pdf), pp. 7–8 | Regular crossings matter. The code has no general resolver for creating, ordering and following all cap branches through critical levels. |
| [V3](../../SHT_DNA/SHT_V3.pdf), p. 8, equations 15–16 | The tangent identities follow by differentiation. The code estimates an inverse-branch derivative from samples instead of evaluating those second derivatives of area and moment. |

For one sublevel interval $[a,b]$, differentiating the cap integrals eliminates the moving-boundary terms because $h-f$ vanishes at both ends. Therefore $A'=b-a$ and $M'=(b^2-a^2)/2$. The two endpoints are $M'/A'\mp A'/2$. Next, $M''-bA''=(b-a)a'$ and $M''-aA''=(b-a)b'$, giving

$$
f'(a)=\frac{A'}{M''-bA''},\qquad f'(b)=\frac{A'}{M''-aA''}.
$$

These identities require the indicated derivatives and nonzero denominators. Near a critical height, dividing by a small width or estimating second derivatives from raster data can be unstable. The exact algebra does not confer numerical stability.

### A counterexample to the aggregate inverse in Theorem 2

The [helix paper](../../SHT_DNA/HelixDNA_SHT.pdf), pp. 3–5, explicitly boxes the aggregate signature $(K,A,C,Q)$ before Theorems 1–3. Here are two allowed sets of six equal tubes with the same entire signature. The example uses actual tubes, including their rounded ends.

Place six identical vertical segments between the same two heights. Give each tube radius 1. Place the transverse centers on a circle of radius $R=10$ in two equilateral triples. The first has angles $0°,120°,240°$. Rotate the second triple relative to the first.

| Rotation of second triple | Configuration | Closest center separation |
|---|---|---:|
| 60° | Regular hexagon | 10 |
| 30° | Alternating 30° and 90° gaps | $20\sin(15°)\approx5.176$ |

Both minimum separations exceed 2. Every nondegenerate section consists of six disjoint disks, each star-shaped about its centroid. $K$ is constant in the interior. Different minimum distances rule out a rigid motion between the two arrangements.

For either triple at any rotation, $\sum p_j=0$ and $\sum p_jp_j^\top=(3R^2/2)I_2$. If the common disk radius at height $h$ is $a(h)$, a disk centered at $p$ contributes $\pi a^2pp^\top+(\pi a^4/4)I_2$ to $Q$. Summing both triples gives, in both configurations,

$$
K=6,\quad A=6\pi a^2,\quad C=0,\quad
Q=\left(3\pi a^2 R^2+\frac{6\pi a^4}{4}\right)I_2.
$$

In the cylindrical interior $a=1$. In both round caps $a=\sqrt{1-d^2}$ at distance $d$ from the segment end plane. Even the end profiles agree. The aggregate map is therefore **many-to-one** under Theorem 2's stated assumptions. This is a continuum result independent of raster precision. The implementation's component centroids distinguish the configurations. The example does not settle the special two-tube theorem or disprove every possible inverse using richer data.

### Other claims in the helix paper

**Theorem 1, p. 4.** Star-shapedness permits a radial function. It does not recover that function from finitely many moments. For instance a square and the same square rotated by 45° have identical second moments about their center. That observation identifies the gap in the slice argument. Proving a statement specifically for single fixed-radius tubes would require additional constraints linking their sections across heights.

**Theorem 3, p. 5.** With two separated components the full component records provide their centroids and moment matrices directly. The aggregate tuple omits those records. An oblique cut, a curved tube or an end cap also requires an argument connecting each planar centroid to a unique centerline point. Unlabeled geometry alone cannot distinguish strand exchange or traversal reversal. The theorem as written does not supply a residue correspondence algorithm.

**Theorem 4, p. 5.** The inequality concerns the forward change in descriptors under a small volume change. An inverse bound would need the opposite direction. Even the stated quadratic forward bound needs qualifications. For fixed height coordinates consider a radius-$r$ tube about a horizontal segment of length $D>0$. At height $z$ its section is a stadium of area

$$
A(z)=2D\sqrt{r^2-z^2}+\pi(r^2-z^2),\qquad |z|<r.
$$

Translate the solid upward by $\delta>0$. Its symmetric-difference volume is $O(\delta)$ because each vertical line through its fixed footprint intersects one interval, moved by $\delta$. On the common support set $z=r-t$ with $\delta\le t\le r/4$, the square-root term alone gives $|A(z)-A(z-\delta)|\ge c\delta/\sqrt t$ for fixed positive $c$ and small $\delta$. This follows from its derivative on $[z-\delta,z]$. The other term changes in the same direction. The integrated squared area error is at least $c^2\delta^2\log(r/(4\delta))$. No uniform constant times the squared volume difference bounds it. This tests the literal, unregistered comparison. Realigning the shapes first or excluding tangential end sections would change the claim.

**Theorem 5, p. 6.** The raw objective is $\int |z(Q)|^2dh$. Its value depends on the origin and rewards elongated cuts. A bounded candidate search can return a maximizer among tested directions without demonstrating a unique natural axis. The centered variant fixes the translation term but does not supply uniqueness. The [previous controlled helix test](mathematical-review.md#4-why-the-twist-formula-works-and-when-it-fails) found an almost transverse preferred axis. The practical PCA mode, raw search and central search need separate names and validation.

**Explicit reconstruction, §3.3, p. 6.** The printed radius is $\sqrt{\operatorname{tr}Q/A-r_0^2}$. A centered straight radius-$r_0$ tube cut perpendicular to its axis has $\operatorname{tr}Q/A=r_0^2/2$. The printed radicand is negative. For a disk centered at $p$, the identity is $\operatorname{tr}Q/A=|p|^2+r_0^2/2$. A disk-specific correction cannot simply be applied to general oblique sections.

**Ideal helix, §4.1, p. 7.** For two disks of area $a_0=\pi r_0^2$ centered at $\pm R(\cos\theta,\sin\theta)$, $z(Q)=2a_0R^2e^{2i\theta}$ and $\operatorname{tr}Q=2a_0R^2+\pi r_0^4$. The manuscript amplitude omits the area factor required by its raw integral definition. The doubled phase survives this correction. Additionally, a straight cylinder oblique to the slicing direction has section area $\pi r_0^2/|\hat t\cdot\ell|$ away from its ends. Fixed disks are an idealization for a tilted helical tangent. The [distance-to-polyline slicer](../src/sht/tube.rs) uses actual tube intersections.

## 5. Winding and local supercoiling

### Three quantities that must be distinguished

The [helix paper](../../SHT_DNA/HelixDNA_SHT.pdf), §§7.4–7.6, pp. 12–14, takes the unweighted midpoint of two strand centroids, $m=(c_1+c_2)/2$, and uses $\rho_{\rm sh}=(2\pi)^{-1}d\arg(m)/dh$. The paper explicitly describes projected winding as a proxy. The relation to twist per unit contour length also needs the Jacobian $dh/ds$ when height is a valid local parameter. A path folding back in height needs separate branches.

[The implementation](../src/sht/helical.rs#L321) uses the area-weighted centroid of all components, subtracts a best-fitting affine function of height, recenters the residual, masks residual radii below 0.5 Å, differentiates retained phases and inserts zero density at masked samples. Area weighting alone can matter. If $c_1=-c_2=p$ then the midpoint vanishes, while the aggregate centroid is $(A_1-A_2)p/(A_1+A_2)$. Unequal areas can make it rotate with the strand even when the midpoint does not move. Detrending a straight line cannot in general remove this rotating contribution.

Only **37 of 1,005** profiles have two components in every requested section at 32 / 0.50 Å. For those 37, the median absolute difference between the current proxy and an unmasked two-centroid angle about the deposited origin is **1.827 turns**. This diagnostic changes several conventions together, assumes one component per strand, and can be unstable near an origin. It does not identify the correct physical winding. At 128 / 0.50 Å only one profile meets that strict all-section condition. Endpoint masking and assignment rules need to be explicit.

The third quantity is a nonlocal Gauss-type writhe calculation on a specified curve. The [wrapped study](../src/bin/wrapped.rs#L104) compares ten deposited structures to constructed controls. The means below are differences in turns.

| Quantity | Archived | Recomputed |
|---|---:|---:|
| [Projected winding](../results/source-verification/wrapped-nucleosome-paper-sht-winding-summary.csv), 48 slices, 0.125 Å | −0.074718 | **−1.194217** |
| [Open strand](../results/wrapped-nucleosome-writhe-convention-summary.csv) | +0.608511 | +0.608511 |
| Tangent extension, 2× | −0.239441 | −0.239441 |
| Indicatrix homotopy, 40 steps | −0.341739 | −0.341739 |

All ten [new winding differences](../results/source-verification/wrapped-nucleosome-paper-sht-winding.csv) are negative. The program's bootstrap interval is [−1.234515, −1.123269]. The sign agrees with the older projection. The magnitude differs substantially. The control choice and closure convention affect the interpretation of the open curves. None of these comparisons establishes a unique linking number.

### Local and global agreement requires consistent integration

The [local supercoiling manuscript](../../SHT_DNA/LocalSupercoiling_profile_σₛₕₜ%28h%29.pdf), pp. 2–4, defines $T_0=N_{\rm bp}/b$, $L=h_{\max}-h_{\min}$ and $\rho_0=T_0/L$. It follows directly that

$$
\sigma(h)=\frac{\rho_{\rm tw}(h)+\rho_{\rm sh}(h)-\rho_0}{\rho_0},
\qquad
\frac{1}{L}\int\sigma(h)\,dh=\frac{T+W-T_0}{T_0}.
$$

This identity is valid when the integrals cover the same support. [sigma.rs](../src/sht/sigma.rs) implements the global expression. The helical path uses the shorter retained strand count and $b=10.5$. It exports densities but does not produce the manuscript's local $\sigma(h)$ profile as a dedicated field. The count is only an estimate of paired bases.

There is a simple numerical test for adding that profile. With $N$ equally spaced cell centers on an interval of length $L$, the current trapezoid weights sum to $L(1-1/N)$ even with all samples present. If the same weights integrate the local profile and the result is divided by the full $L$, it exceeds the code's global expression by $1/N$ from the constant term alone. That is 0.03125 at 32 slices. Dropped endpoints change the mismatch. Use a common integration interval and weights summing to its length, and test the identity after masking. Trimming, smoothing or zeroing some samples does not generally preserve an integral. Agreement is an algebraic consistency check, insufficient to locate physical stress.

## 6. What to do next

1. **Resolve strand correspondence first.** Preserve the indexed analysis as a baseline. Add a versioned residue-to-residue map containing both chain IDs, residue IDs, insertion codes, matched positions, unmatched ends and ambiguous positions. Test direction and register against independent pairing annotations, including gaps, shifted starts and modified residues. Use the 488-entry control to detect regressions. Resolve the five flagged cases against their biological assemblies and mutually compatible conformers. A shorter distance alone is insufficient to install a new default.
2. **Repeat both statistical studies with the map fixed in advance.** Separate slice and residue bounds in the exporter. Keep related sequence pairs together in any future discovery and validation split. Freeze the mapping choices before scoring and reserve an independent test set. Report rejected pairs, event-bearing structures and changes to the eligible population. To test SHT's added value, explicitly include section features in a separate model comparison.
3. **Make phase reliability part of the measurement.** Report the eigenvalue gap, valid interval, coverage and maximum adjacent unwrapped phase change. Mark unresolved angles as unavailable. Independently refine height and transverse spacing and test translations. Keep 1BNA and the earlier ten-turn synthetic helix as regression cases. Before interpreting winding, show the strand midpoint, weighted centroid and detrended residual separately.
4. **Narrow the manuscript claims.** Retain the one-dimensional regular-cap result. Revise the aggregate inverse and stability statements, the raw-moment invariance claim and the disk formulas. Present per-component data as additional information. Define a common local/global quadrature and check it on known geometry. Independent labels or controls are still needed for claims about physical supercoiling, stress and biological function.
5. **Keep versions visible.** The [comparison ledger](../results/source-verification/comparisons.csv) shows 40 exact matches, four changed files and one new branch export. Preserve those distinctions in any paper or release. Record the moment basis, projected origin, mask, endpoint convention, axis, tube radius, grid sizes, correspondence rule and input digests alongside every future result.

The missing 8VO0 coordinate does not block any of these steps. It is absent from both smaller input lists. The main unresolved evidence is independently validated strand correspondence and physical ground truth.
