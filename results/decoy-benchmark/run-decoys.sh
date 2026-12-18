#!/bin/bash
# Decoy benchmark batch runner. Deterministic: first 100 server models per
# target in C-locale alphabetical order. Failures are counted and reported,
# never silently dropped (decoy-eval refuses joins under ten models; the
# verdict requires >=90 per target).
set -u
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
BIN="$ROOT/target/release/protein-sections"
EVAL="$ROOT/target/release/decoy-eval"
TMALIGN="$ROOT/data/decoys/3DRobot1.0/bin/TMalign"
DATA="$ROOT/data/casp14"
OUT="$ROOT/results/decoy-benchmark"
export LC_ALL=C
mkdir -p "$OUT/scores" "$OUT/tm" "$OUT/per-model"
if [ "$#" -gt 0 ]; then
  TARGETS="$*"
else
  TARGETS="T1024 T1025 T1026"
fi
# shellcheck disable=SC2086
for T in $TARGETS; do
  mkdir -p "$OUT/scores/$T"
  "$BIN" "$DATA/targets/$T.pdb" --chains auto \
    --residual-csv "$OUT/scores/$T/NATIVE.csv" >/dev/null 2>"$OUT/$T.native.stderr" \
    || { echo "NATIVE FAILED $T"; exit 1; }
  : > "$OUT/tm/$T.csv"
  echo "model,tm_score" > "$OUT/tm/$T.csv"
  joined=0
  failed=0
  # shellcheck disable=SC2012
  for m in $(ls "$DATA/srv/$T/$T" | head -100); do
    base="$OUT/per-model/$T-$m"
    if "$BIN" "$DATA/srv/$T/$T/$m" --chains auto \
        --residual-csv "$OUT/scores/$T/$m.csv" >/dev/null 2>"$base.stderr"; then
      tm=$("$TMALIGN" "$DATA/srv/$T/$T/$m" "$DATA/targets/$T.pdb" </dev/null 2>/dev/null \
        | grep "normalized by length of Chain_2" \
        | awk '{print $2}')
      if [ -n "$tm" ]; then
        echo "$m,$tm" >> "$OUT/tm/$T.csv"
        joined=$((joined + 1))
      else
        echo "TMALIGN-NO-SCORE $T $m" >> "$OUT/run.log"
        failed=$((failed + 1))
      fi
    else
      echo "SHT-FAILED $T $m" >> "$OUT/run.log"
      failed=$((failed + 1))
    fi
  done
  echo "$T joined=$joined failed=$failed" >> "$OUT/run.log"
  "$EVAL" --scores "$OUT/scores/$T" --tm "$OUT/tm/$T.csv" --target "$T" \
    > "$OUT/per-model-$T.csv" 2> "$OUT/$T.eval.stderr" \
    || echo "EVAL-FAILED $T" >> "$OUT/run.log"
done
POOLED_ARGS=""
# shellcheck disable=SC2086
for T in $TARGETS; do
  POOLED_ARGS="$POOLED_ARGS --pool=$OUT/per-model-$T.csv"
done
# shellcheck disable=SC2086
"$EVAL" $POOLED_ARGS > "$OUT/per-model-POOLED.csv" 2> "$OUT/POOLED.eval.stderr" || echo "EVAL-FAILED POOLED" >> "$OUT/run.log"
echo done
