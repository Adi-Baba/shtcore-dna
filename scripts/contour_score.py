#!/usr/bin/env python3
"""Turn ambiguity-preserving contour-section CSVs into benchmark score bins.

This is the sequence/geometry join for the external plectoneme benchmark. It
never chooses a nearest residue: every contour interval in each section is
mapped through an explicit residue-index-to-base-position table. The output
score is excess multipass occupancy, ``max(K-2, 0)``, averaged over all
intersecting intervals in a 250-bp bin.

Mapping contract:
    entry_id,strand_index,residue_index,construct_id,base_position_bp

The section CSV is produced by ``contour-apex --csv``. Its
``contour_intervals`` field contains values such as ``s0:25-26@0.82``.
Missing mappings, malformed intervals, or duplicate residue keys fail closed.
"""

from __future__ import annotations

import argparse
import csv
import math
import pathlib
import re
from collections import defaultdict

INTERVAL = re.compile(r"^s(\d+):(\d+)-(\d+)@([0-9.eE+-]+)$")
MAPPING_COLUMNS = ("entry_id", "strand_index", "residue_index", "construct_id", "base_position_bp")
SECTION_COLUMNS = ("entry_id", "axis_choice", "slice_index", "k", "contour_intervals")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mapping", type=pathlib.Path, required=True)
    parser.add_argument("--slices", type=pathlib.Path, nargs="+", required=True)
    parser.add_argument("--output", type=pathlib.Path, required=True)
    parser.add_argument("--audit", type=pathlib.Path)
    parser.add_argument("--bin-size", type=int, default=250)
    args = parser.parse_args()
    if args.bin_size <= 0:
        raise SystemExit("--bin-size must be positive")
    mapping = read_mapping(args.mapping)
    scores, audit = score_sections(args.slices, mapping, args.bin_size)
    with args.output.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["construct_id", "bin_start_bp", "bin_end_bp", "score"])
        for (construct, start, end), values in sorted(scores.items()):
            writer.writerow([construct, start, end, f"{sum(values) / len(values):.12g}"])
    if args.audit:
        write_audit(args.audit, audit)
    print(f"score_bins\t{len(scores)}")
    print(f"output\t{args.output}")
    if args.audit:
        print(f"audit\t{args.audit}")
    return 0


def read_mapping(path: pathlib.Path):
    mapping = {}
    construct_by_entry = {}
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        require(reader.fieldnames, MAPPING_COLUMNS, path)
        for line, row in enumerate(reader, 2):
            try:
                entry = (row.get("entry_id") or "").strip()
                construct = (row.get("construct_id") or "").strip()
                key = (entry, int(row["strand_index"]), int(row["residue_index"]))
                value = (construct, int(row["base_position_bp"]))
            except (KeyError, ValueError) as error:
                raise ValueError(f"{path}:{line}: malformed mapping: {error}") from error
            if not entry or not construct:
                raise ValueError(f"{path}:{line}: entry_id and construct_id must be non-empty")
            if key[1] < 0 or key[2] < 0 or value[1] < 0 or key in mapping:
                raise ValueError(f"{path}:{line}: duplicate/invalid mapping key {key}")
            previous_construct = construct_by_entry.setdefault(entry, construct)
            if previous_construct != construct:
                raise ValueError(
                    f"{path}:{line}: entry {entry!r} maps to multiple constructs "
                    f"({previous_construct!r}, {construct!r})"
                )
            mapping[key] = value
    if not mapping:
        raise ValueError(f"{path}: no mapping rows")
    return mapping


def score_sections(paths, mapping, bin_size):
    scores = defaultdict(list)
    audits = []
    for path in paths:
        with path.open(newline="") as handle:
            reader = csv.DictReader(handle)
            require(reader.fieldnames, SECTION_COLUMNS, path)
            for line, row in enumerate(reader, 2):
                entry = row["entry_id"]
                try:
                    slice_index = int(row["slice_index"])
                    k = int(row["k"])
                except (KeyError, ValueError) as error:
                    raise ValueError(f"{path}:{line}: malformed section identity: {error}") from error
                if k < 0:
                    raise ValueError(f"{path}:{line}: k must be non-negative")
                intervals = []
                raw = (row.get("contour_intervals") or "").strip()
                mapped_intervals = []
                touched_bins = set()
                if raw:
                    for encoded in raw.split(";"):
                        match = INTERVAL.fullmatch(encoded)
                        if not match:
                            raise ValueError(f"{path}:{line}: malformed contour interval {encoded!r}")
                        strand, start, end, fraction = match.groups()
                        fraction_value = float(fraction)
                        if not math.isfinite(fraction_value) or not 0.0 <= fraction_value <= 1.0:
                            raise ValueError(f"{path}:{line}: contour fraction must lie in [0,1]")
                        key_start = (entry, int(strand), int(start))
                        key_end = (entry, int(strand), int(end))
                        if key_start not in mapping or key_end not in mapping:
                            raise ValueError(f"{path}:{line}: contour interval lacks explicit residue mapping")
                        construct_start, base_start = mapping[key_start]
                        construct_end, base_end = mapping[key_end]
                        if construct_start != construct_end or base_end < base_start:
                            raise ValueError(f"{path}:{line}: contour interval reverses construct order")
                        intervals.append((construct_start, int(strand), base_start, base_end, fraction_value))
                        mapped_intervals.append(
                            f"{construct_start}:s{int(strand)}:{base_start}-{base_end}@{fraction_value:.12g}"
                        )
                excess = max(k - 2, 0)
                if excess and not intervals:
                    raise ValueError(
                        f"{path}:{line}: multipass section has no explicit contour mapping"
                    )
                for construct, strand, base_start, base_end, fraction in intervals:
                    # A segment touches every 250-bp bin it crosses. Keep
                    # repeated contour intervals: that multiplicity is the
                    # signal, not an ambiguity to discard.
                    first = (base_start // bin_size) * bin_size
                    last = (base_end // bin_size) * bin_size
                    for start in range(first, last + bin_size, bin_size):
                        scores[(construct, start, start + bin_size)].append(float(excess))
                        touched_bins.add((construct, start, start + bin_size))
                audits.append({
                    "entry_id": entry,
                    "axis_choice": row.get("axis_choice", ""),
                    "slice_index": slice_index,
                    "k": k,
                    "interval_count": len(intervals),
                    "multipass_excess": excess,
                    "mapped_constructs": "|".join(sorted({item[0] for item in intervals})),
                    "contour_intervals": raw,
                    "mapped_intervals": ";".join(mapped_intervals),
                    "touched_bin_count": len(touched_bins),
                    # More than one contour interval in the same section is
                    # retained as ambiguity; no nearest interval is chosen.
                    "ambiguous_interval_count": max(0, len(intervals) - 1),
                })
    if not scores:
        raise ValueError("section files produced no mapped score bins")
    return scores, audits


def write_audit(path, rows):
    columns = [
        "entry_id",
        "axis_choice",
        "slice_index",
        "k",
        "interval_count",
        "multipass_excess",
        "mapped_constructs",
        "contour_intervals",
        "mapped_intervals",
        "touched_bin_count",
        "ambiguous_interval_count",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def require(actual, expected, path):
    missing = [column for column in expected if column not in set(actual or [])]
    if missing:
        raise ValueError(f"{path}: missing columns {missing}")


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except ValueError as error:
        raise SystemExit(f"error: {error}") from error

