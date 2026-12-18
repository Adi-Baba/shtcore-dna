#!/usr/bin/env python3
"""Validate the checked-in atomistic protein-bent SHT control panel.

The panel is intentionally geometry-only.  This audit recomputes its aggregate
K/lineage/apex fields from the raw contour exporter CSVs and refuses to treat a
static structure as a writhe trajectory.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


EXPECTED = {
    "1IHF": {"max_k": 5, "mean_k": 2.4375, "multipass": 0.5, "intersections": 41, "hits": 31},
    "5J0N": {"max_k": 17, "mean_k": 5.8125, "multipass": 0.96875, "intersections": 186, "hits": 179},
    "5J0O": {"max_k": 4, "mean_k": 1.5, "multipass": 0.0625, "intersections": 25, "hits": 25},
}


def rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def check_entry(root: Path, entry: str) -> dict[str, float | int]:
    base = root / entry
    slices = rows(base / "contour-slices.csv")
    if not slices:
        raise ValueError(f"{entry}: empty contour-slices.csv")
    ks = [int(row["k"]) for row in slices]
    intersections = sum(int(row["intersection_count"]) for row in slices)
    hits = sum(int(row["component_hit_count"]) for row in slices)
    events = rows(base / "lineage-events.csv")
    apex = rows(base / "apex.csv")
    if not apex:
        raise ValueError(f"{entry}: no ambiguity-preserving apex windows")
    result = {
        "max_k": max(ks),
        "mean_k": sum(ks) / len(ks),
        "multipass": sum(k >= 3 for k in ks) / len(ks),
        "intersections": intersections,
        "hits": hits,
        "events": len(events),
        "apex_rows": len(apex),
    }
    expected = EXPECTED[entry]
    for key in ("max_k", "intersections", "hits"):
        if result[key] != expected[key]:
            raise AssertionError(f"{entry}: {key}={result[key]} != {expected[key]}")
    for key in ("mean_k", "multipass"):
        if abs(float(result[key]) - float(expected[key])) > 1e-12:
            raise AssertionError(f"{entry}: {key}={result[key]} != {expected[key]}")
    return result


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--root",
        type=Path,
        default=Path(__file__).resolve().parents[1] / "results" / "ihf-sht-controls",
    )
    args = parser.parse_args()
    for entry in EXPECTED:
        result = check_entry(args.root, entry)
        print(
            f"{entry}: max_k={result['max_k']} mean_k={result['mean_k']:.6f} "
            f"multipass={result['multipass']:.6f} intersections={result['intersections']} "
            f"hits={result['hits']} apex_rows={result['apex_rows']} "
            "delta_wr=not_identifiable_no_matched_straight_control"
        )
    print("status=ok static_geometry_only")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
