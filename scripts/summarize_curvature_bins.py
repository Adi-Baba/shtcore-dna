#!/usr/bin/env python3
"""Summarize the top and bottom predicted bins for construct audits."""

from __future__ import annotations

import argparse
import csv
import pathlib


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=pathlib.Path, required=True)
    parser.add_argument("--output", type=pathlib.Path, required=True)
    args = parser.parse_args()
    groups = {}
    with args.input.open(newline="") as handle:
        for row in csv.DictReader(handle):
            groups.setdefault(row["construct_id"], []).append(row)
    with args.output.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["construct_id", "bin_count", "top_bin_start_bp", "top_score", "bottom_score", "range"])
        for construct in sorted(groups):
            rows = groups[construct]
            scores = [float(row["score"]) for row in rows]
            top = max(rows, key=lambda row: float(row["score"]))
            writer.writerow([
                construct,
                len(rows),
                top["bin_start_bp"],
                f"{float(top['score']):.12g}",
                f"{min(scores):.12g}",
                f"{max(scores) - min(scores):.12g}",
            ])
    print(f"constructs\t{len(groups)}")
    print(f"output\t{args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

