#!/usr/bin/env python3
"""Build a small, provenance-preserving nucleosome function cohort.

Inputs are downloaded public files, not inferred labels:
  * Sahrhage et al. (Life Sci Alliance 2024) supplementary SAM-like files,
    containing 147-bp nucleosomal/linker sequences from the Guo2014/CD4+
    training set.
  * Nucleosome Explorer chrII.gff and sacCer3 chrII reference sequence,
    providing an independent yeast nucleosome-positioning map.

The output is deliberately small and audit-friendly. It is a label fixture for
the supervised-function gate, not a biological claim or a production dataset.
"""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path


def read_sam_sequences(path: Path, prefix: str, limit: int) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    with path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 11:
                raise ValueError(f"{path}: expected SAM-like sequence columns")
            # The deposited rows include two mapping placeholders before the
            # sequence; locate the unique 147-base field instead of assuming
            # a strict SAM column number.
            sequence = next(
                (field.upper() for field in fields[9:] if len(field) == 147),
                "",
            )
            if len(sequence) != 147 or set(sequence) - set("ACGT"):
                continue
            index = len(rows)
            rows.append(
                {
                    "source": "Sahrhage2024-Guo2014-CD4",
                    "id": f"{prefix}-{fields[3]}",
                    "group_id": f"sahrhage-{prefix}-{index // 4:03d}",
                    "sequence": sequence,
                    "label": "1" if prefix == "nucleosomal" else "0",
                }
            )
            if len(rows) >= limit:
                break
    return rows


def read_fasta(path: Path) -> str:
    sequence = "".join(
        line.strip().upper()
        for line in path.open()
        if not line.startswith(">")
    )
    if len(sequence) < 147 or set(sequence) - set("ACGT"):
        raise ValueError(f"invalid chromosome FASTA: {path}")
    return sequence


def read_intervals(path: Path) -> list[tuple[int, int, str]]:
    intervals: list[tuple[int, int, str]] = []
    pattern = re.compile(r"^(\d+)\.\.(\d+)$")
    for line in path.open():
        if not line.startswith("known_nucleosome"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 3:
            continue
        match = pattern.match(fields[2])
        if match is None:
            raise ValueError(f"unparseable interval: {fields[2]}")
        start, end = int(match.group(1)), int(match.group(2))
        if end - start + 1 != 147:
            raise ValueError(f"unexpected nucleosome length: {start}..{end}")
        intervals.append((start, end, fields[1]))
    if not intervals:
        raise ValueError(f"no known_nucleosome rows in {path}")
    return sorted(intervals)


def yeast_rows(gff: Path, fasta: Path, limit: int) -> list[dict[str, str]]:
    sequence = read_fasta(fasta)
    intervals = read_intervals(gff)
    positives = []
    for index, (start, end, name) in enumerate(intervals[:limit]):
        positives.append(
            {
                "source": "NucleosomeExplorer-S288c-chrII",
                "id": f"yeast-positive-{name}",
                "group_id": f"yeast-positive-{index // 2:03d}",
                "sequence": sequence[start - 1 : end],
                "label": "1",
            }
        )

    # Use the midpoint of each sufficiently long inter-nucleosome gap.  These
    # are negative/linker labels from the same published map, not synthetic
    # random controls.  Keep windows disjoint and away from mapped footprints.
    gaps: list[tuple[int, int]] = []
    cursor = 1
    for start, end, _ in intervals:
        if start - cursor >= 147:
            gaps.append((cursor, start - 1))
        cursor = end + 1
    if len(sequence) - cursor + 1 >= 147:
        gaps.append((cursor, len(sequence)))
    negatives = []
    for index, (start, end) in enumerate(gaps[:limit]):
        center = (start + end) // 2
        window_start = max(start, center - 73)
        window_start = min(window_start, end - 146)
        negatives.append(
            {
                "source": "NucleosomeExplorer-S288c-chrII",
                "id": f"yeast-negative-gap-{index:03d}",
                "group_id": f"yeast-negative-{index // 2:03d}",
                "sequence": sequence[window_start - 1 : window_start + 146],
                "label": "0",
            }
        )
    if len(negatives) < len(positives):
        raise ValueError("not enough inter-nucleosome gaps for matched negatives")
    return positives + negatives[: len(positives)]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--sahrhage-nucleosomal", type=Path, required=True)
    parser.add_argument("--sahrhage-linker", type=Path, required=True)
    parser.add_argument("--yeast-gff", type=Path, required=True)
    parser.add_argument("--yeast-fasta", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--per-class", type=int, default=24)
    args = parser.parse_args()
    if args.per_class < 4:
        raise SystemExit("--per-class must be at least 4")
    rows = read_sam_sequences(args.sahrhage_nucleosomal, "nucleosomal", args.per_class)
    rows += read_sam_sequences(args.sahrhage_linker, "linker", args.per_class)
    # chrII.gff is a deliberately small curated map (four usable gaps); keep
    # the independent cohort matched rather than fabricating linker labels.
    rows += yeast_rows(args.yeast_gff, args.yeast_fasta, min(args.per_class // 2, 4))
    expected = args.per_class * 2 + 2 * min(args.per_class // 2, 4)
    if len(rows) < expected:
        raise SystemExit(f"insufficient rows: {len(rows)}")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["source", "id", "group_id", "sequence", "label"],
        )
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {len(rows)} rows to {args.output}")


if __name__ == "__main__":
    main()
