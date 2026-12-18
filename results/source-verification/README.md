# Source verification · 17 December 2026

See the [interpretation and derivations](../../docs/source-verification.md). The input fingerprints, fresh measurements and analysis scripts here are separate from the archived studies. The primary implementation is unchanged.

## Provenance

The run used Rust and Cargo 1.94.0 and Python 3.12.3 on Linux. Paths in the checksum lists and the example below are relative to `shtdna-core/`. The original PDFs and mmCIF files remain in the sibling folders. Use `sha256sum -c results/source-verification/sources.sha256` and the corresponding command for `coordinates.sha256` to verify local inputs. [hashes.py](hashes.py) records the input versions. The digests identify this local snapshot. They cannot establish which revision generated older files.

[prepare.py](prepare.py) copies Rust sources under `target/tmp/verification`. It restricts distance tests to conservative boxes around the projected segments, padded by the radius and one extra cell. The lattice, point-to-segment test, flood fill and moment summation order are unchanged. It redirects the fixed input paths for two binaries and adds a second calculation to the kink batch. Neither the baseline section analysis nor chain selection uses the new ordering. For the second calculation both traces are truncated to the shorter length before comparing the two orders. Diagnostic printing does not affect the sorted baseline export.

The stock and accelerated binaries produced identical kink structure and event CSVs on 102D, 1BNA, 1AOI, 1KX5 and 5J0N. All ten wrapped cases were also run through the stock binary. The stock comparison column in [comparisons.csv](comparisons.csv) refers to those 28 tables only. The accelerated scans do not constitute an independent implementation of SHT.

## Replay

Use a clean copy of the workspace if you want to retain this verification run. The following commands replace only files under this audit directory and temporary build paths. The Bash example assumes no conflicting file at the temporary PDB link. The stock binary has hard-coded relative paths, so it must run in its own working directory. The scripts need only the Python standard library. The large scans can take several minutes each.

```bash
set -euo pipefail
o=results/source-verification
v=target/tmp/verification
data=../PDB/dataset/hard_dataset/structures
cargo build --release --locked --offline --workspace --bins
python3 -B "$o/prepare.py"
mkdir -p "$v/results" "$v/stock/results"
target/release/shape-primitives "$data" --threads 2 --out "$o/shape-primitives.csv"
"$v/kink-lineage" "$data" --threads 4 --out-prefix "$o/cohort" > "$v/fresh-diag.csv"
"$v/sequence-sht" --manifest "$v/curated.tsv" --structure-root "$data" --output-dir "$v/rebuilt"
python3 -B scripts/hard_apex_cohort.py --analyze "$v/analyze" \
  --sequence-joined "$v/rebuilt/sequence-sht-joined-steps.csv" \
  --sequence-summary "$v/rebuilt/sequence-sht-summary.csv" \
  --axis pca --slices 32 --cell-size 0.50 --out "$o/hard-apex-geometric.csv" \
  --bootstrap-out "$o/hard-apex-bootstrap.csv"
for b in curated controls; do
  rustc --edition=2024 -O --extern shtdna="$v/libshtdna.rlib" "$o/$b.rs" -o "$v/$b"
done
"$v/curated" > "$o/curated.csv" 2> "$o/curated-exclusions.tsv"
python3 -B -c "import csv; print(*(r['entry_id'] for r in csv.DictReader(open('$o/shape-primitives.csv')) if r['status']=='ok' and 10<=int(r['paired_residues'])<=25),sep='\n')" |
  "$v/controls" > "$o/controls.csv"
rustc --edition=2024 -O --crate-name shtdna --crate-type=lib src/lib.rs -o "$v/libshtdna_stock.rlib"
rustc --edition=2024 -O --extern shtdna="$v/libshtdna_stock.rlib" "$o/origin.rs" -o "$v/origin"
"$v/origin" > "$o/origin.csv"
(cd "$v" && ./wrapped && ./linker-closure)
cp "$v"/results/wrapped-nucleosome-paper-sht-winding*.csv "$o/"
stock="$PWD/target/release/wrapped"
ln -sT "$PWD/../PDB" "$v/PDB"
(cd "$v/stock" && "$stock")
unlink "$v/PDB"
python3 -B "$o/score.py"
python3 -B "$o/compare.py"
```

The observed origin check linked the release library built by Cargo. The explicit stock library build above selects the same unmodified source without picking among hashed Cargo artifacts. The control IDs were read from the archived features during verification and checked against every freshly generated eligible ID. The two feature files are byte-identical.

## Reading the outputs

- [comparisons.csv](comparisons.csv) records byte comparisons with the archived outputs. The stock check is separate. Intermediate wrapped, sequence and linker files live under the build directory. The two changed winding tables are copied here.
- [curated.csv](curated.csv) has one row per entry and requested grid. `kept` counts nonempty slices. The literal pair winding diagnostic requires every requested slice to be retained with two components. It assumes they represent distinct strands, uses the deposited transverse origin and applies no small-radius mask. A blank value means this test was inapplicable. It is a sensitivity diagnostic.
- [geometry.json](geometry.json) gives absolute differences in turns. All inequalities are strict, calculated from nine-decimal output. The half-turn cutoff describes effect size and has no inferential role.
- [direction.csv](direction.csv) and [oriented-events.csv](oriented-events.csv) store diagnostics for successful geometry rows. The coordinates of the tubes never move during this reindexing test. The selected midpoint path changes. The two prominence fields distinguish the kink and primitive calculations. NaN means the primitive calculation failed its input criteria.
- [controls.csv](controls.csv) groups identical unordered pairs of observed component-ID strings in the original within-strand order. New group numbers are assigned on first occurrence. The control checks canonical equal-length reverse complements without numbering jumps. This is a sequence consistency check. It does not establish the spatial register of all pairs.
- [sensitivity.json](sensitivity.json) contains the two fits, the equal-length refits, the held-out subset with unseen pairs, the kink co-location test and the common-eligibility sensitivity check. The two in-window feature tables use identical entry IDs. The score script repeats the structure bootstrap and the primary effect estimates, without a new permutation test or confirmatory verdict.
