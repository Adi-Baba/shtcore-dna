#!/usr/bin/env python3
"""Build an explicit contour mapping table from residue assignments.

The assignment audit is intentionally the only source of strand identity and
residue order.  No nearest-height lookup is performed.  Strand indices are
assigned once per entry using sorted deposited chain identifiers, and the
residue index is used as the base position only when no explicit
``base_position_bp`` column is present.  The latter is suitable for short
structural smoke tests, not for the 250-bp experimental benchmark unless the
audit carries a validated sequence-coordinate map.
"""

from __future__ import annotations

import argparse
import csv
import pathlib

REQUIRED = ("entry", "chain", "residue_index")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--assignments", type=pathlib.Path, required=True)
    parser.add_argument("--output", type=pathlib.Path, required=True)
    parser.add_argument("--construct-column", default="entry")
    args = parser.parse_args()
    rows = read_assignments(args.assignments, args.construct_column)
    with args.output.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["entry_id", "strand_index", "residue_index", "construct_id", "base_position_bp"])
        for row in rows:
            writer.writerow(row)
    print(f"mapping_rows\t{len(rows)}")
    print(f"output\t{args.output}")
    return 0


def read_assignments(path: pathlib.Path, construct_column: str):
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        require(reader.fieldnames, REQUIRED, path)
        chain_indices: dict[tuple[str, str], int] = {}
        grouped: dict[str, set[str]] = {}
        raw = []
        for line, row in enumerate(reader, 2):
            try:
                entry = (row["entry"] or "").strip()
                chain = (row["chain"] or "").strip()
                residue = int(row["residue_index"])
                construct = (row.get(construct_column) or entry).strip()
                explicit_position = (row.get("base_position_bp") or "").strip()
                position = int(explicit_position) if explicit_position else residue
            except (KeyError, ValueError) as error:
                raise ValueError(f"{path}:{line}: malformed assignment: {error}") from error
            if not entry or not chain or not construct or residue < 0 or position < 0:
                raise ValueError(f"{path}:{line}: missing/negative assignment field")
            grouped.setdefault(entry, set()).add(chain)
            raw.append((entry, chain, residue, construct, position))
        for entry, chains in grouped.items():
            if len(chains) != 2:
                raise ValueError(f"{path}: entry {entry} must have exactly two assigned chains")
            for index, chain in enumerate(sorted(chains)):
                chain_indices[(entry, chain)] = index
    result = []
    seen = set()
    for entry, chain, residue, construct, position in raw:
        key = (entry, chain_indices[(entry, chain)], residue)
        if key in seen:
            raise ValueError(f"{path}: duplicate residue assignment {key}")
        seen.add(key)
        result.append((entry, key[1], residue, construct, position))
    return sorted(result, key=lambda row: (row[0], row[1], row[2]))


def require(actual, expected, path):
    missing = [column for column in expected if column not in set(actual or [])]
    if missing:
        raise ValueError(f"{path}: missing columns {missing}")


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except ValueError as error:
        raise SystemExit(f"error: {error}") from error
