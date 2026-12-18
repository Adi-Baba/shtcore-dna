#!/usr/bin/env python3
"""Extract a reproducible native-duplex replicate cohort from delta-melt.

The public delta-melt repository stores one fitted thermodynamic row per UV
melting experiment in ``final_all/new.csv``.  This script deliberately keeps
those rows as replicate observations; it never expands a published mean or
standard deviation into pseudo-replicates.  The selected ``*_at_done``
directories are the unmodified/native duplex controls.  Contexts documented
by the source repository as non-two-state are excluded.

The output carries the full 12-mer scaffold sequence transcribed from the
source's Figure 8A diagram (``CGTG`` + context + ``ACGGC``), plus the measured
three-base context as an audit field.  This reconstruction is explicit so
the nearest-neighbour model does not mistake a context-only label for a
three-base duplex.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
from pathlib import Path


NON_TWO_STATE = {"aaa", "aag", "cac", "gac", "gag", "tag"}
SOURCE = "Rangadurai2022-delta-melt-native-duplex"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--source-root",
        type=Path,
        required=True,
        help="path to the cloned alhashimilab/delta-melt-data repository",
    )
    parser.add_argument("--output", type=Path, required=True)
    return parser.parse_args()


def context_from_dir(directory: Path) -> str:
    match = re.fullmatch(r"scaf2_([acgt]{3})_at_done", directory.name.lower())
    if match is None:
        raise ValueError(f"unexpected native-duplex directory: {directory}")
    return match.group(1).upper()


def extract(source_root: Path) -> list[dict[str, str]]:
    root = source_root / "figure9" / "cary_uv"
    if not root.is_dir():
        raise FileNotFoundError(f"missing Cary UV directory: {root}")
    rows: list[dict[str, str]] = []
    for directory in sorted(root.glob("scaf2_*_at_done")):
        context = context_from_dir(directory)
        if context.lower() in NON_TWO_STATE:
            continue
        table = directory / "final_all" / "new.csv"
        if not table.is_file():
            raise FileNotFoundError(f"missing fitted replicate table: {table}")
        with table.open(newline="") as handle:
            records = csv.DictReader(handle)
            for record in records:
                filename = (record.get("filename") or "").strip()
                if filename in {"", "avg", "std"}:
                    continue
                energy = float(record["delG_37C"])
                if not math.isfinite(energy):
                    raise ValueError(f"non-finite delG_37C in {table}: {filename}")
                rows.append(
                    {
                        "source": SOURCE,
                        # Figure 8A fixes the scaffold outside W-A-Y; the
                        # folder context supplies W-A-Y for each native WT
                        # control.  Keep this transformation visible below.
                        "sequence": f"CGTG{context}ACGGC",
                        "replicate_id": filename,
                        "free_energy_kcal_mol": f"{energy:.12f}",
                        # The source reports the fitted ΔG at 37 °C.  Sodium
                        # is the 100 mM NaCl native-duplex condition for this
                        # A-T opening panel; pH is not represented by the
                        # current replicate contract and is retained in docs.
                        "temperature_k": "310.15",
                        "sodium_molar": "0.100",
                        "transition_class": "duplex_motif_two_state",
                        "context": context,
                        "source_file": str(table.relative_to(source_root)),
                    }
                )
    if not rows:
        raise ValueError("no eligible native-duplex replicate rows found")
    return rows


def main() -> None:
    args = parse_args()
    rows = extract(args.source_root)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "source",
        "sequence",
        "replicate_id",
        "free_energy_kcal_mol",
        "temperature_k",
        "sodium_molar",
        "transition_class",
        "context",
        "source_file",
    ]
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    contexts = sorted({row["sequence"] for row in rows})
    print(f"rows={len(rows)} contexts={len(contexts)} output={args.output}")


if __name__ == "__main__":
    main()
