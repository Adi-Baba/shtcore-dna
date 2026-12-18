# shtcore-dna

**Shape–Height Transform (SHT) for DNA geometry** · Rust 2024 · No external Rust dependencies

A plane through a straight DNA double helix often cuts two separate regions, one
per strand. When DNA wraps around a protein, the same plane can cut several
stretches of each strand. `shtcore-dna` counts those regions, measures their
shape and tracks how they split or merge as the plane moves along an axis.

[Quick start](#quick-start) · [Analyze a duplex](#analyze-a-duplex) · [Mathematics](#mathematics) · [Research findings](#research-findings) · [Workflows](docs/workflows.md) · [Tests](#tests)

## Quick start

Run six synthetic DNA examples with Rust and Cargo (tested with Rust 1.94).
The demo generates its own coordinates. These shell commands keep new output
under `target/demo/` so the archived results stay intact.

```bash
git clone https://github.com/Adi-Baba/shtcore-dna.git
cd shtcore-dna
cargo build --release --locked --bin geometry-fixtures
mkdir -p target/demo
(cd target/demo && ../release/geometry-fixtures)
cut -d, -f1,6-8 target/demo/results/geometric-shape-observables.csv
```

At height $h$, $K(h)$ counts the connected regions in
the cross-section. The demo calls a slice *multipass* when $K(h) \ge 3$.
These values use the middle half of the slices and a 0.125 Å grid.

| Synthetic shape | Multipass fraction | Mean $K$ | Maximum $K$ |
| --- | ---: | ---: | ---: |
| A-DNA, B-DNA and Z-DNA, each | 0% | 2.000 | 2 |
| Kinked duplex | 0% | 2.000 | 2 |
| Wrapped duplex | 100% | 6.625 | 9 |
| Plectoneme | 100% | 8.531 | 10 |

The kinked and straight examples have the same component counts. Detecting
a kink requires more information than $K(h)$ alone.

[Shape definitions](src/sht/geometry.rs) · [Demo calculations](src/bin/geometry-fixtures.rs)

## Analyze a duplex

Supply an mmCIF or PDB file with C4′ coordinates for two DNA chains.
Replace `duplex.cif` and `A,B` with your file and chain IDs. The reader uses
the first model. Check coverage for modified nucleotides because the reader
skips `HETATM` records.

```bash
cargo run --release --locked --bin analyze -- duplex.cif \
  --chains A,B --axis pca --slices 200 --check-convergence 2 \
  --csv target/profile/slices.csv \
  --components-csv target/profile/components.csv \
  --lineage-nodes-csv target/profile/nodes.csv \
  --lineage-edges-csv target/profile/edges.csv \
  --lineage-events-csv target/profile/events.csv
```

| Output | What to inspect |
| --- | --- |
| Terminal summary | Selected chains, axis, valid slices, twist in turns and `convergence_passes` |
| `slices.csv` | Height, component count, total area, centroid, moments and twist density |
| `components.csv` | Individual regions that a slice average would combine |
| `nodes.csv`, `edges.csv`, `events.csv` | Correspondences between slices, including births, deaths, splits and merges |

**Check two kinds of resolution.** `--check-convergence 2` compares the
original grid with one at half the spacing while holding the axis fixed.
The CSVs contain the original profile. Repeat with `--slices 400` to check
height sampling. Sparse slices can reverse the estimated twist sign even
when the grid check passes.

[Analysis options and examples](docs/workflows.md#duplex-analysis) · [CSV definitions](src/sht/export.rs) · [Convergence criteria](src/sht/convergence.rs)

## Mathematics

1. **Build the tubes.** Join consecutive C4′ positions on each strand with
   line segments and take all points within a radius $r_0$ of either path.
2. **Slice the union.** Intersect the tubes with planes perpendicular to the
   chosen axis. Count connected regions using grid cells that share an edge.
3. **Measure rotation.** Let $C$ be the centered second-moment matrix of the
   whole section. The principal direction repeats every half-turn, so the
   code unwraps the doubled angle before dividing by two.

$$
\theta(h) = \tfrac{1}{2}\operatorname{unwrap}\!\left[\operatorname{atan2}(2C_{xy}, C_{xx}-C_{yy})\right],
\qquad \rho_{\mathrm{twist}}(h) = \frac{1}{2\pi}\frac{d\theta}{dh}.
$$

The density is in turns per ångström. Nearly circular sections have a poorly
defined direction. Multiple passes can mix unrelated orientations, so keep
the component tables when studying wrapped DNA. The CLI reports projected
axis winding separately. Computing Gauss writhe requires a specified curve.

[Mathematical review](docs/mathematical-review.md) · [Tube sections](src/sht/tube.rs) · [Twist](src/sht/twist.rs) · [Lineage](src/sht/lineage.rs) · [Writhe](src/sht/writhe.rs)

## Research findings

The [research plan](ToDo.md) asks whether SHT can detect reproducible
changes in DNA wrapped around human histones. The first proposed comparison
looks at matched sequences with and without CpG methylation. This question
remains open. Modified-residue coverage and strand pairing need verification first.

| Question | Evidence in this repository |
| --- | --- |
| How many curated structures produced profiles? | [1,005 of 1,008 chain pairs](docs/source-verification.md) completed all four grids. Three pairs included RNA. This measures processing coverage. |
| Does axis choice matter? | On [three straight duplexes](results/straight-control-panel/straight-control-panel.md), the PCA axis kept the maximum count at two. The raw anisotropy axis produced extra regions on all three. |
| Do splits and merges cluster near kinks? | The [pairing analysis](docs/source-verification.md#kinks-and-lineage-events) found no clear positive enrichment. Changing strand order changed which structures qualified. |
| Can SHT predict plectoneme locations? | The [experimental comparison](results/external-plectoneme-benchmark/benchmark-status.md) still lacks measured density labels and verified trajectories. |

The [coordinate audit](results/source-verification/README.md) records inputs,
hashes and replay commands. The archived CSVs preserve earlier runs. For
example, the wrapped demo still reaches $K=9$, but its estimated twist
changed from −0.008 to +0.698 turns. See the
[comparison of runs](docs/mathematical-review.md#fresh-fixture-outputs-versus-saved-values)
before reusing archived twist or winding values.

## Repository guide

| Start here | Contents |
| --- | --- |
| [Workflows and inputs](docs/workflows.md) | Command examples for contour mapping, calibration, protein controls and benchmarks |
| [Rust library](src/lib.rs) | [Structure readers](src/io/), [geometry](src/geom/) and [SHT calculations](src/sht/) in the `shtdna` crate |
| [Command-line tools](src/bin/) | Structure analysis, synthetic examples and cohort reports |
| [Python scripts](scripts/) | Data preparation, statistical analysis and benchmark checks |
| [Decoy evaluation](shtdna-decoy/) | Separate workspace crate for comparing predicted protein structures with reference models |
| [Documentation](docs/) and [results](results/) | Methods, limitations, archived tables and validation reports |

## Tests

The tests run from a clean checkout. The Python suite uses Python 3 and
`pytest`. The last two commands use the Rustfmt and Clippy components.

```bash
cargo test --workspace --all-targets --locked
python3 -m pytest -q scripts
cargo fmt --all --check
cargo clippy --workspace --all-targets --locked -- -D warnings
```

The [integration tests](tests/) include ideal helices, wrapped structures
and component tracking. Replaying the full structural studies requires the
[external inputs described in the workflow guide](docs/workflows.md#external-inputs).
