#!/usr/bin/env python3
"""Validate metadata needed before a fixed-condition C4' trajectory run.

This is a metadata gate, not a coordinate parser. The Rust mmCIF adapter
still performs the authoritative C4' atom, model identity/order, and geometry
checks. This manifest prevents an unstated sequence, linking condition, force,
or provenance from entering the trajectory workflow.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import math
import pathlib

REQUIRED_COLUMNS = (
    "trajectory_id",
    "coordinate_file",
    "atom_name",
    "sequence",
    "sequence_sha256",
    "linking_number",
    "superhelical_density",
    "force_pN",
    "condition_id",
    "source",
)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=pathlib.Path, required=True)
    args = parser.parse_args()
    rows = read_manifest(args.input)
    print(f"trajectory_rows\t{len(rows)}")
    print(f"manifest\t{args.input}")
    return 0


def read_manifest(path: pathlib.Path) -> list[dict[str, object]]:
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        require_columns(reader.fieldnames, REQUIRED_COLUMNS, path)
        rows: list[dict[str, object]] = []
        seen: set[str] = set()
        for line, row in enumerate(reader, 2):
            trajectory_id = text(row, "trajectory_id", line)
            if trajectory_id in seen:
                raise ValueError(f"{path}:{line}: duplicate trajectory_id {trajectory_id!r}")
            seen.add(trajectory_id)
            coordinate_file = text(row, "coordinate_file", line)
            coordinate_path = pathlib.Path(coordinate_file)
            if not coordinate_path.is_absolute():
                coordinate_path = path.parent / coordinate_path
            if not coordinate_path.is_file():
                raise ValueError(
                    f"{path}:{line}: coordinate_file does not exist: {coordinate_file}"
                )
            atom_name = text(row, "atom_name", line)
            if atom_name != "C4'":
                raise ValueError(
                    f"{path}:{line}: atom_name must be exactly C4' (got {atom_name!r})"
                )
            sequence = "".join(text(row, "sequence", line).split()).upper()
            if not sequence or any(base not in "ACGT" for base in sequence):
                raise ValueError(f"{path}:{line}: sequence must be non-empty A/C/G/T")
            digest = text(row, "sequence_sha256", line).lower()
            expected_digest = hashlib.sha256(sequence.encode()).hexdigest()
            if digest != expected_digest:
                raise ValueError(f"{path}:{line}: sequence_sha256 does not match sequence")
            linking_number = optional_number(row, "linking_number", line)
            superhelical_density = optional_number(row, "superhelical_density", line)
            if linking_number is None and superhelical_density is None:
                raise ValueError(
                    f"{path}:{line}: provide linking_number or superhelical_density"
                )
            force = number(row, "force_pN", line)
            if force < 0:
                raise ValueError(f"{path}:{line}: force_pN must be non-negative")
            rows.append(
                {
                    "trajectory_id": trajectory_id,
                    "coordinate_file": str(coordinate_path),
                    "atom_name": atom_name,
                    "sequence": sequence,
                    "sequence_sha256": digest,
                    "linking_number": linking_number,
                    "superhelical_density": superhelical_density,
                    "force_pN": force,
                    "condition_id": text(row, "condition_id", line),
                    "source": text(row, "source", line),
                }
            )
    if not rows:
        raise ValueError(f"{path}: no trajectory rows")
    return rows


def require_columns(actual, required, path):
    missing = [column for column in required if column not in set(actual or [])]
    if missing:
        raise ValueError(f"{path}: missing columns {missing}")


def text(row, column, line):
    value = (row.get(column) or "").strip()
    if not value:
        raise ValueError(f"line {line}: empty {column}")
    return value


def number(row, column, line):
    try:
        value = float(row.get(column) or "")
    except ValueError as error:
        raise ValueError(f"line {line}: {column} must be numeric") from error
    if not math.isfinite(value):
        raise ValueError(f"line {line}: {column} must be finite")
    return value


def optional_number(row, column, line):
    if not (row.get(column) or "").strip():
        return None
    return number(row, column, line)


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except ValueError as error:
        raise SystemExit(f"error: {error}")
