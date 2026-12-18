#!/usr/bin/env python3
"""Run paper-tube SHT on the curated hard-DNA cohort and test apex/sequence alignment.

This script deliberately calls the Rust ``analyze`` binary.  It does not use the
legacy Gaussian/PCA proxy implementation.  An operational apex is reported only
for a profile containing a section with K(h)>2 (a genuine multipass signature):
the highest-K slice, breaking ties by absolute projected axis-winding density.
Sequence energy is read from the independently generated sequence-sht slice
table; no base identity is inferred from C4' coordinates here.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import random
import subprocess
import tempfile
from pathlib import Path


def ranks(values: list[float]) -> list[float]:
    order = sorted(range(len(values)), key=lambda i: (values[i], i))
    out = [0.0] * len(values)
    pos = 0
    while pos < len(order):
        end = pos + 1
        while end < len(order) and values[order[end]] == values[order[pos]]:
            end += 1
        rank = (pos + end - 1) / 2.0
        for j in order[pos:end]:
            out[j] = rank
        pos = end
    return out


def pearson(left: list[float], right: list[float]) -> float | None:
    if len(left) < 3 or len(left) != len(right):
        return None
    ml = sum(left) / len(left)
    mr = sum(right) / len(right)
    dl = [x - ml for x in left]
    dr = [x - mr for x in right]
    den = math.sqrt(sum(x * x for x in dl) * sum(x * x for x in dr))
    if den <= 1e-15:
        return None
    return sum(x * y for x, y in zip(dl, dr)) / den


def spearman(left: list[float], right: list[float]) -> float | None:
    return pearson(ranks(left), ranks(right))


def percentile(values: list[float], value: float) -> float:
    if not values:
        return math.nan
    return sum(x <= value for x in values) / len(values)


def parse_args() -> argparse.Namespace:
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--metadata",
        type=Path,
        default=root.parent / "PDB/dataset/hard_dataset/curated_nonredundant_duplex_metadata.json",
    )
    parser.add_argument(
        "--structures",
        type=Path,
        default=root.parent / "PDB/dataset/hard_dataset/structures",
    )
    parser.add_argument(
        "--analyze",
        type=Path,
        default=root / "target/release/analyze",
    )
    parser.add_argument(
        "--sequence-joined",
        type=Path,
        default=root / "results/hard-apex-sequence/sequence-sht-joined-steps.csv",
        help="Residue-step energy table; slice interpolation is recomputed here.",
    )
    parser.add_argument(
        "--sequence-summary",
        type=Path,
        default=root / "results/hard-apex-sequence/sequence-sht-summary.csv",
        help="Assignment audit used to reject non-monotone axial joins.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=root / "results/hard-apex-geometric.csv",
    )
    parser.add_argument(
        "--bootstrap-out",
        type=Path,
        default=root / "results/hard-apex-bootstrap.csv",
    )
    parser.add_argument("--slices", type=int, default=32)
    parser.add_argument("--cell-size", type=float, default=0.50)
    parser.add_argument("--axis", choices=("pca", "raw-anisotropy"), default="pca")
    parser.add_argument("--limit", type=int, default=0, help="0 means all records")
    return parser.parse_args()


def load_sequence_energy(path: Path) -> dict[str, list[list[tuple[float, float]]]]:
    by_entry: dict[str, dict[str, list[tuple[float, float]]]] = {}
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle):
            if row.get("level") != "aggregate":
                continue
            start = row.get("height_start_angstrom", "")
            end = row.get("height_end_angstrom", "")
            value = row.get("free_energy_density_kcal_mol_per_angstrom", "")
            if not start or not end or not value:
                continue
            try:
                energy = float(value)
                midpoint = (float(start) + float(end)) / 2.0
            except (KeyError, ValueError):
                continue
            by_entry.setdefault(row["entry"], {}).setdefault(row["chain"], []).append((midpoint, energy))
    return {entry: list(chains.values()) for entry, chains in by_entry.items()}


def load_sequence_orientation(path: Path) -> dict[str, list[str]]:
    orientations: dict[str, list[str]] = {}
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle):
            if row.get("level") == "aggregate" and row.get("entry") and row.get("orientation"):
                orientations.setdefault(row["entry"], []).append(row["orientation"])
    return orientations


def interpolate(points: list[tuple[float, float]], height: float) -> float | None:
    points = sorted(points)
    if not points or height < points[0][0] or height > points[-1][0]:
        return None
    for (left_h, left_e), (right_h, right_e) in zip(points, points[1:]):
        if left_h <= height <= right_h:
            if abs(right_h - left_h) <= 1e-12:
                return (left_e + right_e) / 2.0
            fraction = (height - left_h) / (right_h - left_h)
            return left_e + fraction * (right_e - left_e)
    return points[-1][1]


def run_one(
    entry: str,
    chains: list[str],
    metadata: dict,
    structures: Path,
    analyze: Path,
    slices: int,
    cell_size: float,
    axis: str,
    temporary: Path,
    sequence_energy: dict[str, list[list[tuple[float, float]]]],
    sequence_orientation: dict[str, list[str]],
) -> dict[str, object]:
    cif = structures / f"{entry}.cif"
    csv_path = temporary / f"{entry}.csv"
    command = [
        str(analyze),
        str(cif),
        "--chains",
        ",".join(chains),
        "--axis",
        axis,
        "--slices",
        str(slices),
        "--cell-size",
        str(cell_size),
        "--csv",
        str(csv_path),
    ]
    base: dict[str, object] = {
        "entry": entry,
        "chains": "|".join(chains),
        "title": metadata.get("title", ""),
        "resolution_A": (metadata.get("resolution") or [""])[0],
        "status": "ok",
    }
    orientations = sequence_orientation.get(entry, [])
    join_valid = len(orientations) == 2 and set(orientations) == {"Increasing", "Decreasing"}
    base.update(
        sequence_orientation="|".join(orientations),
        sequence_axis_order_valid=str(join_valid).lower(),
    )
    try:
        completed = subprocess.run(command, text=True, capture_output=True, timeout=300)
    except (OSError, subprocess.TimeoutExpired) as error:
        base.update(status="error", error=str(error))
        return base
    if completed.returncode != 0 or not csv_path.exists():
        detail = completed.stderr.strip() or completed.stdout.strip()
        base.update(status="error", error=detail[-1000:])
        return base
    try:
        rows = list(csv.DictReader(csv_path.open(newline="")))
        finite = [r for r in rows if r.get("k") and r.get("height_angstrom")]
        k_values = [int(r["k"]) for r in finite]
        winding = [abs(float(r["rho_axis_winding"])) for r in finite]
        twist = [float(r["rho_twist"]) for r in finite]
        if not finite:
            raise ValueError("no finite slice rows")
        max_k = max(k_values)
        multi = [i for i, k in enumerate(k_values) if k > 2]
        apex_candidates = [i for i, k in enumerate(k_values) if k == max_k and k > 2]
        apex = max(apex_candidates, key=lambda i: (winding[i], -i)) if apex_candidates else None
        energy_points = sequence_energy.get(entry, [])
        energy_values = []
        for row in finite:
            height = float(row["height_angstrom"])
            values = [value for points in energy_points if (value := interpolate(points, height)) is not None]
            energy_values.append(sum(values) / len(values) if values else math.nan)
        paired = [(winding[i], energy_values[i]) for i in range(len(finite)) if math.isfinite(energy_values[i])]
        # Lower free energy is the prediction; negate it for positive alignment.
        rho_energy = spearman([x for x, _ in paired], [-y for _, y in paired])
        apex_energy = energy_values[apex] if apex is not None else math.nan
        finite_energy = [x for x in energy_values if math.isfinite(x)]
        apex_energy_percentile = (
            percentile(finite_energy, apex_energy) if math.isfinite(apex_energy) else math.nan
        )
        min_index = min(
            (i for i, value in enumerate(energy_values) if math.isfinite(value)),
            key=lambda i: energy_values[i],
            default=None,
        )
        base.update(
            slices=len(finite),
            max_k=max_k,
            multipass_fraction=(len(multi) / len(finite)),
            mean_k=(sum(k_values) / len(k_values)),
            max_abs_axis_winding=max(winding),
            max_abs_twist_density=max(abs(x) for x in twist),
            apex_slice=(int(finite[apex]["slice_index"]) if apex is not None else ""),
            apex_height_A=(float(finite[apex]["height_angstrom"]) if apex is not None else math.nan),
            apex_energy_density=(apex_energy if math.isfinite(apex_energy) else math.nan),
            apex_energy_percentile=(apex_energy_percentile if math.isfinite(apex_energy_percentile) else math.nan),
            min_energy_slice=(int(finite[min_index]["slice_index"]) if min_index is not None else ""),
            apex_to_min_energy_slice=(abs(apex - min_index) if apex is not None and min_index is not None else ""),
            slice_spearman_axis_energy=(rho_energy if rho_energy is not None else math.nan),
        )
    except (KeyError, ValueError, IndexError) as error:
        base.update(status="error", error=f"slice parse: {error}")
    return base


def bootstrap(rows: list[dict[str, object]], seed: int = 20261118, draws: int = 5000) -> list[dict[str, object]]:
    usable = [
        r for r in rows if r.get("status") == "ok" and r.get("sequence_axis_order_valid") == "true"
        and isinstance(r.get("slice_spearman_axis_energy"), float)
        and math.isfinite(r["slice_spearman_axis_energy"])
    ]
    multipass = [r for r in usable if int(r.get("max_k", 0)) > 2]
    if not multipass:
        return [{"metric": "mean_spearman_axis_vs_low_energy", "n": 0, "estimate": math.nan, "ci_low": math.nan, "ci_high": math.nan}]
    values = [float(r["slice_spearman_axis_energy"]) for r in multipass]
    rng = random.Random(seed)
    estimates = []
    for _ in range(draws):
        sample = [values[rng.randrange(len(values))] for _ in values]
        estimates.append(sum(sample) / len(sample))
    estimates.sort()
    return [{
        "metric": "mean_spearman_axis_vs_low_energy",
        "n": len(values),
        "estimate": sum(values) / len(values),
        "ci_low": estimates[int(0.025 * (len(estimates) - 1))],
        "ci_high": estimates[int(0.975 * (len(estimates) - 1))],
    }]


def main() -> None:
    args = parse_args()
    metadata = json.loads(args.metadata.read_text())
    sequence_energy = load_sequence_energy(args.sequence_joined)
    sequence_orientation = load_sequence_orientation(args.sequence_summary)
    entries = list(metadata.items())[: args.limit or None]
    args.out.parent.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, object]] = []
    with tempfile.TemporaryDirectory(prefix="sht-apex-") as directory:
        temporary = Path(directory)
        for index, (entry, record) in enumerate(entries, 1):
            row = run_one(
                entry, record["chain_ids"], record, args.structures, args.analyze,
                args.slices, args.cell_size, args.axis, temporary, sequence_energy,
                sequence_orientation,
            )
            rows.append(row)
            if index % 100 == 0:
                print(f"processed {index}/{len(entries)}", flush=True)
    columns = [
        "entry", "chains", "title", "resolution_A", "status", "error", "sequence_orientation",
        "sequence_axis_order_valid", "slices", "max_k",
        "multipass_fraction", "mean_k", "max_abs_axis_winding", "max_abs_twist_density",
        "apex_slice", "apex_height_A", "apex_energy_density", "apex_energy_percentile",
        "min_energy_slice", "apex_to_min_energy_slice", "slice_spearman_axis_energy",
    ]
    with args.out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    bootstrap_rows = bootstrap(rows)
    with args.bootstrap_out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["metric", "n", "estimate", "ci_low", "ci_high"])
        writer.writeheader()
        writer.writerows(bootstrap_rows)
    print(f"rows {len(rows)}")
    print(f"successful {sum(row.get('status') == 'ok' for row in rows)}")
    print(f"multipass {sum(row.get('status') == 'ok' and int(row.get('max_k', 0)) > 2 for row in rows)}")


if __name__ == "__main__":
    main()
