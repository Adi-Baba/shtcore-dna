#!/usr/bin/env python3
"""Validate and compare sequence/plectoneme benchmark tables.

The eLife source paper publishes the assay design and model code, but states
that raw measured density values are available from the corresponding authors.
This script therefore has two modes:

* absent input: write a machine-readable access blocker and stop without
  inventing measurements;
* supplied input: validate 250-bp construct/bin rows, join supplied baseline
  and SHT scores, and report held-out sequence-identity-level bootstrap
  metrics.

Required label columns:
construct_id,sequence,bin_start_bp,bin_end_bp,plectoneme_density,
measurement_sd,replicate_count,control_class,source,source_figure

Baseline and SHT score files use:
construct_id,bin_start_bp,bin_end_bp,score
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import math
import pathlib
import statistics
from collections import defaultdict

LABEL_COLUMNS = (
    "construct_id",
    "sequence",
    "bin_start_bp",
    "bin_end_bp",
    "plectoneme_density",
    "measurement_sd",
    "replicate_count",
    "control_class",
    "source",
    "source_figure",
)
SCORE_COLUMNS = ("construct_id", "bin_start_bp", "bin_end_bp", "score")
GATE_COLUMNS = (
    "construct_id",
    "refinement_ok",
    "mirror_ok",
    "axis_stability_ok",
)
OPTIONAL_GATE_BOOLEAN_COLUMNS = (
    "convention_sign_ok",
    "straight_control_ok",
    "trajectory_adapter_ok",
)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=pathlib.Path, required=True)
    parser.add_argument("--baseline", type=pathlib.Path)
    parser.add_argument("--sht", type=pathlib.Path)
    parser.add_argument(
        "--gates",
        type=pathlib.Path,
        help=(
            "construct-level SHT validity gates. Required when --sht is "
            "provided; columns are construct_id, refinement_ok, mirror_ok, "
            "axis_stability_ok; optional straight_control_ok and diagnostics "
            "are preserved."
        ),
    )
    parser.add_argument("--output-dir", type=pathlib.Path, required=True)
    parser.add_argument("--seed", type=int, default=20261118)
    parser.add_argument("--resamples", type=int, default=2000)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    if not args.input.exists():
        write_unavailable(args)
        return 0
    try:
        labels = read_labels(args.input)
        baseline = read_scores(args.baseline) if args.baseline else {}
        sht = read_scores(args.sht) if args.sht else {}
        gates = read_gates(args.gates) if args.gates else {}
        audit = validate_join(labels, baseline, sht, gates)
    except ValueError as error:
        write_invalid_input(args.output_dir, str(error))
        return 2
    write_audit(args.output_dir / "benchmark-audit.csv", audit)
    metrics, verdict = evaluate(labels, baseline, sht, gates, args.seed, args.resamples)
    write_metrics(args.output_dir / "benchmark-metrics.csv", metrics)
    detail = (
        "validated labels and computed held-out construct bootstrap metrics"
        if metrics
        else f"comparison not run: {verdict}"
    )
    write_status(
        args.output_dir,
        verdict,
        detail,
        len(labels),
    )
    return 0


def read_labels(path: pathlib.Path) -> list[dict[str, object]]:
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        require_columns(reader.fieldnames, LABEL_COLUMNS, path)
        rows: list[dict[str, object]] = []
        sequence_by_construct: dict[str, str] = {}
        for line, row in enumerate(reader, 2):
            construct = text(row, "construct_id", line)
            sequence = "".join(text(row, "sequence", line).split()).upper()
            if not sequence or any(base not in "ACGT" for base in sequence):
                raise ValueError(f"{path}:{line}: sequence must contain only A/C/G/T")
            previous_sequence = sequence_by_construct.setdefault(construct, sequence)
            if previous_sequence != sequence:
                raise ValueError(
                    f"{path}:{line}: construct {construct!r} changes sequence across bins"
                )
            start = integer(row, "bin_start_bp", line)
            end = integer(row, "bin_end_bp", line)
            density = number(row, "plectoneme_density", line)
            if start < 0 or end <= start or end - start != 250:
                raise ValueError(f"{path}:{line}: bins must be non-empty 250-bp intervals")
            if end > len(sequence):
                raise ValueError(
                    f"{path}:{line}: bin end {end} exceeds supplied full-construct sequence length {len(sequence)}"
                )
            if density < 0:
                raise ValueError(f"{path}:{line}: density must be non-negative")
            sd = optional_number(row, "measurement_sd", line)
            if sd is not None and sd < 0:
                raise ValueError(f"{path}:{line}: measurement_sd must be non-negative")
            replicates = integer(row, "replicate_count", line)
            if replicates < 1:
                raise ValueError(f"{path}:{line}: replicate_count must be positive")
            rows.append(
                {
                    "construct_id": construct,
                    "sequence": sequence,
                    "bin_start_bp": start,
                    "bin_end_bp": end,
                    "plectoneme_density": density,
                    "measurement_sd": sd,
                    "replicate_count": replicates,
                    "control_class": text(row, "control_class", line),
                    "source": text(row, "source", line),
                    "source_figure": text(row, "source_figure", line),
                }
            )
    if not rows:
        raise ValueError(f"{path}: no rows")
    return rows


def read_scores(path: pathlib.Path) -> dict[tuple[str, int, int], float]:
    if not path.exists():
        raise ValueError(f"score file does not exist: {path}")
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        require_columns(reader.fieldnames, SCORE_COLUMNS, path)
        result: dict[tuple[str, int, int], float] = {}
        for line, row in enumerate(reader, 2):
            key = (
                text(row, "construct_id", line),
                integer(row, "bin_start_bp", line),
                integer(row, "bin_end_bp", line),
            )
            if key[1] < 0 or key[2] <= key[1] or key[2] - key[1] != 250:
                raise ValueError(f"{path}:{line}: score bins must be non-negative 250-bp intervals")
            score = number(row, "score", line)
            if score < 0:
                raise ValueError(f"{path}:{line}: score must be non-negative")
            if key in result:
                raise ValueError(f"{path}:{line}: duplicate score key {key}")
            result[key] = score
    return result


def read_gates(path: pathlib.Path) -> dict[str, dict[str, object]]:
    if not path.exists():
        raise ValueError(f"gate file does not exist: {path}")
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        require_columns(reader.fieldnames, GATE_COLUMNS, path)
        result: dict[str, dict[str, object]] = {}
        for line, row in enumerate(reader, 2):
            construct = text(row, "construct_id", line)
            if construct in result:
                raise ValueError(f"{path}:{line}: duplicate gate row {construct}")
            parsed = {"construct_id": construct}
            for column in GATE_COLUMNS[1:]:
                parsed[column] = boolean(row, column, line)
            for column in OPTIONAL_GATE_BOOLEAN_COLUMNS:
                value = (row.get(column) or "").strip()
                if value:
                    parsed[column] = boolean(row, column, line)
            for column in (
                "axis_choice",
                "refinement_delta",
                "mirror_error",
                "axis_stability_delta",
                "straight_control_max_k",
                "straight_control_multipass_fraction",
                "straight_control_resolution_delta",
                "trajectory_source",
                "gate_reason",
            ):
                value = (row.get(column) or "").strip()
                if value:
                    if column.endswith(("_delta", "_error")) or column in {
                        "straight_control_max_k",
                        "straight_control_multipass_fraction",
                    }:
                        parsed[column] = number(row, column, line)
                        if column == "straight_control_resolution_delta" and parsed[column] < 0:
                            raise ValueError(
                                f"line {line}: straight_control_resolution_delta must be non-negative"
                            )
                        if column == "straight_control_max_k" and parsed[column] < 0:
                            raise ValueError(
                                f"line {line}: straight_control_max_k must be non-negative"
                            )
                        if column == "straight_control_multipass_fraction" and not 0 <= parsed[column] <= 1:
                            raise ValueError(
                                f"line {line}: straight_control_multipass_fraction must be in [0, 1]"
                            )
                    else:
                        parsed[column] = value
            parsed["gate_pass"] = all(parsed[column] for column in GATE_COLUMNS[1:])
            result[construct] = parsed
    if not result:
        raise ValueError(f"{path}: no gate rows")
    return result


def validate_join(labels, baseline, sht, gates=None):
    gates = gates or {}
    seen = set()
    audit = []
    for row in labels:
        key = (row["construct_id"], row["bin_start_bp"], row["bin_end_bp"])
        if key in seen:
            raise ValueError(f"duplicate measured bin {key}")
        seen.add(key)
        gate = gates.get(row["construct_id"])
        joined = {
            **row,
            "baseline_score": baseline.get(key),
            "sht_score": sht.get(key),
            "baseline_status": "matched" if key in baseline else "missing",
            "sht_status": "matched" if key in sht else "missing",
            "gate_status": "passed"
            if gate and gate["gate_pass"] and trajectory_gate_pass(gate)
            else ("failed" if gate else "missing"),
            "gate_axis_choice": gate.get("axis_choice") if gate else None,
            "gate_refinement_ok": gate.get("refinement_ok") if gate else None,
            "gate_mirror_ok": gate.get("mirror_ok") if gate else None,
            "gate_axis_stability_ok": gate.get("axis_stability_ok") if gate else None,
            "gate_convention_sign_ok": gate.get("convention_sign_ok") if gate else None,
            "gate_straight_control_ok": gate.get("straight_control_ok") if gate else None,
            "gate_trajectory_adapter_ok": gate.get("trajectory_adapter_ok") if gate else None,
        }
        for column in (
            "axis_choice",
            "refinement_delta",
            "mirror_error",
            "axis_stability_delta",
            "straight_control_max_k",
            "straight_control_multipass_fraction",
            "straight_control_resolution_delta",
            "trajectory_source",
            "gate_reason",
        ):
            audit_column = column if column == "gate_reason" else f"gate_{column}"
            joined[audit_column] = gate.get(column) if gate else None
        audit.append(joined)
    return audit


def trajectory_gate_pass(gate):
    """Whether construct-level trajectory provenance is explicit and valid."""
    return bool(
        gate
        and gate.get("trajectory_adapter_ok") is True
        and gate.get("trajectory_source")
    )


def evaluate(labels, baseline, sht, gates=None, seed=20261118, resamples=2000):
    gates = gates or {}
    if not baseline or not sht:
        return [], "inconclusive_missing_baseline_or_sht_scores"
    if not gates:
        return [], "inconclusive_missing_sht_gates"
    label_keys = {
        (row["construct_id"], row["bin_start_bp"], row["bin_end_bp"])
        for row in labels
    }
    if any(key not in baseline for key in label_keys) or any(key not in sht for key in label_keys):
        return [], "inconclusive_incomplete_score_join"
    sequence_by_construct = {}
    for row in labels:
        construct = row["construct_id"]
        sequence = row["sequence"]
        if construct in sequence_by_construct and sequence_by_construct[construct] != sequence:
            return [], "inconclusive_inconsistent_construct_sequence"
        sequence_by_construct[construct] = sequence
    grouped = defaultdict(list)
    for row in labels:
        key = (row["construct_id"], row["bin_start_bp"], row["bin_end_bp"])
        if key in baseline and key in sht:
            grouped[row["construct_id"]].append(
                (row["plectoneme_density"], baseline[key], sht[key], row["bin_start_bp"])
            )
    if len(grouped) < 2:
        return [], "inconclusive_fewer_than_two_constructs"
    missing = sorted(construct for construct in grouped if construct not in gates)
    if missing:
        return [], "inconclusive_missing_sht_gates"
    missing_trajectory_adapter = sorted(
        construct
        for construct in grouped
        if not trajectory_gate_pass(gates[construct])
    )
    if missing_trajectory_adapter:
        return [], "inconclusive_missing_trajectory_adapter"
    failed = sorted(construct for construct in grouped if not gates[construct]["gate_pass"])
    sign_failed = sorted(
        construct
        for construct in grouped
        if gates[construct].get("convention_sign_ok") is False
    )
    if sign_failed:
        return [], "falsified_geometric_convention"
    straight_control_failed = sorted(
        construct
        for construct in grouped
        if gates[construct].get("straight_control_ok") is False
    )
    if straight_control_failed:
        return [], "tube_model_limitation_gate_failure"
    if failed:
        return [], "tube_model_limitation_gate_failure"
    if not has_relaxed_control(labels):
        return [], "inconclusive_missing_relaxed_controls"
    # Split by sequence identity, not merely construct label, so duplicate
    # sequence variants cannot leak across train and held-out partitions.
    split = {
        construct: "test" if held_out(sequence_by_construct[construct]) else "train"
        for construct in grouped
    }
    train = [construct for construct in grouped if split[construct] == "train"]
    test = [construct for construct in grouped if split[construct] == "test"]
    if not train or not test:
        return [], "inconclusive_split_has_empty_partition"
    per_construct = []
    for construct in test:
        values = grouped[construct]
        observed = [v[0] for v in values]
        base = [v[1] for v in values]
        s = [v[2] for v in values]
        per_construct.append(
            {
                "construct_id": construct,
                "split": "held_out",
                "baseline_spearman": spearman(observed, base),
                "sht_spearman": spearman(observed, s),
                "sht_minus_baseline": spearman(observed, s) - spearman(observed, base),
                "baseline_localization_error_bp": localization_error(values, 1),
                "sht_localization_error_bp": localization_error(values, 2),
                "baseline_event_enrichment": event_enrichment(values, 1),
                "sht_event_enrichment": event_enrichment(values, 2),
            }
        )
    for row in per_construct:
        row["sht_minus_baseline_localization_error_bp"] = (
            row["sht_localization_error_bp"] - row["baseline_localization_error_bp"]
        )
        row["sht_minus_baseline_event_enrichment"] = (
            row["sht_event_enrichment"] - row["baseline_event_enrichment"]
        )
    ci_metrics = (
        "baseline_spearman",
        "sht_spearman",
        "sht_minus_baseline",
        "baseline_localization_error_bp",
        "sht_localization_error_bp",
        "sht_minus_baseline_localization_error_bp",
        "baseline_event_enrichment",
        "sht_event_enrichment",
        "sht_minus_baseline_event_enrichment",
    )
    ci = {}
    for index, metric in enumerate(ci_metrics):
        values = [row[metric] for row in per_construct]
        ci[metric] = bootstrap_ci(values, seed + index * 104_729, resamples)
    deltas = [row["sht_minus_baseline"] for row in per_construct]
    lower, upper = ci["sht_minus_baseline"]
    verdict = "support_sht_incremental_value" if lower > 0.0 else "inconclusive_no_incremental_value"
    summary = {
        "construct_id": "__held_out_summary__",
        "split": "held_out",
        "baseline_spearman": statistics.fmean(row["baseline_spearman"] for row in per_construct),
        "sht_spearman": statistics.fmean(row["sht_spearman"] for row in per_construct),
        "sht_minus_baseline": statistics.fmean(deltas),
        "baseline_localization_error_bp": statistics.fmean(row["baseline_localization_error_bp"] for row in per_construct),
        "sht_localization_error_bp": statistics.fmean(row["sht_localization_error_bp"] for row in per_construct),
        "sht_minus_baseline_localization_error_bp": statistics.fmean(
            row["sht_minus_baseline_localization_error_bp"] for row in per_construct
        ),
        "baseline_event_enrichment": statistics.fmean(row["baseline_event_enrichment"] for row in per_construct),
        "sht_event_enrichment": statistics.fmean(row["sht_event_enrichment"] for row in per_construct),
        "sht_minus_baseline_event_enrichment": statistics.fmean(
            row["sht_minus_baseline_event_enrichment"] for row in per_construct
        ),
        "verdict": verdict,
    }
    for metric, (ci_low, ci_high) in ci.items():
        summary[f"{metric}_ci_low"] = ci_low
        summary[f"{metric}_ci_high"] = ci_high
    # Preserve the original compact field names for downstream consumers.
    summary["delta_ci_low"] = lower
    summary["delta_ci_high"] = upper
    per_construct.append(summary)
    return per_construct, verdict


def held_out(sequence: str) -> bool:
    # Stable, data-independent split: identical sequences stay together even
    # when they occur under different construct IDs or control labels.
    return int(hashlib.sha256(sequence.encode()).hexdigest()[:8], 16) % 5 == 0


def has_relaxed_control(labels):
    """Require an explicitly named relaxed/nicked control before comparison."""
    markers = ("relaxed", "nicked", "nick")
    return any(
        any(marker in row["control_class"].lower() for marker in markers)
        for row in labels
    )


def spearman(left, right):
    if len(left) < 2 or len(set(left)) < 2 or len(set(right)) < 2:
        return 0.0
    return pearson(rank(left), rank(right))


def rank(values):
    order = sorted(range(len(values)), key=lambda i: values[i])
    result = [0.0] * len(values)
    index = 0
    while index < len(order):
        end = index + 1
        while end < len(order) and values[order[end]] == values[order[index]]:
            end += 1
        average = (index + end - 1) / 2.0
        for position in order[index:end]:
            result[position] = average
        index = end
    return result


def pearson(left, right):
    lm = statistics.fmean(left)
    rm = statistics.fmean(right)
    numerator = sum((a - lm) * (b - rm) for a, b in zip(left, right))
    denominator = math.sqrt(sum((a - lm) ** 2 for a in left) * sum((b - rm) ** 2 for b in right))
    return numerator / denominator if denominator else 0.0


def localization_error(values, predictor_index):
    observed = max(values, key=lambda row: row[0])[3]
    predicted = max(values, key=lambda row: row[predictor_index])[3]
    return abs(predicted - observed)


def event_enrichment(values, predictor_index):
    cutoff = sorted(row[0] for row in values)[max(0, int(0.75 * len(values)) - 1)]
    predicted = sorted(values, key=lambda row: row[predictor_index], reverse=True)
    top_count = max(1, math.ceil(len(values) * 0.25))
    selected = predicted[:top_count]
    observed_events = sum(row[0] >= cutoff for row in selected)
    expected = top_count * sum(row[0] >= cutoff for row in values) / len(values)
    return observed_events / expected if expected > 0 else 0.0


def bootstrap_ci(values, seed, resamples):
    if not values or resamples < 100:
        return (float("nan"), float("nan"))
    state = seed & ((1 << 64) - 1)
    estimates = []
    for _ in range(resamples):
        sample = []
        for _ in values:
            state ^= state >> 12
            state ^= (state << 25) & ((1 << 64) - 1)
            state ^= state >> 27
            sample.append(values[(state * 2685821657736338717) % len(values)])
        estimates.append(statistics.fmean(sample))
    estimates.sort()
    return (quantile(estimates, 0.025), quantile(estimates, 0.975))


def quantile(values, probability):
    position = probability * (len(values) - 1)
    low = math.floor(position)
    high = math.ceil(position)
    if low == high:
        return values[low]
    return values[low] + (values[high] - values[low]) * (position - low)


def write_unavailable(args):
    write_status(
        args.output_dir,
        "blocked_raw_labels_unavailable",
        "The public article API/XML, version-of-record PDF, and all five supporting DOCX files expose parameters, sequences, rendered figures, and construction materials but no machine-readable measured-density table; the PDF points to manuscript/supporting files and the transparent-reporting form explicitly says no source data were deposited, with reported data available from corresponding authors upon request. No numeric labels were present in this checkout. The trajectory audit rejects the public oxDNA archives because they contain coarse-grained nucleotide sites rather than atom-labelled C4' coordinates; three York all-atom candidates are also recorded, but their archives are inaccessible or otherwise unverified for C4' content. No measurements or positive result were fabricated.",
        0,
    )
    with (args.output_dir / "benchmark-audit.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["status", "source", "raw_labels", "controls", "action"])
        writer.writerow(["blocked", "eLife 7:e36557", "not_deposited_here", "250_bp_bins_and_relaxed_controls_reported", "request_raw_tables_from_corresponding_authors"])
    # Always replace any prior metrics artifact so a blocked run cannot leave
    # stale successful-comparison rows in the output directory.
    write_metrics(
        args.output_dir / "benchmark-metrics.csv",
        [{"status": "blocked_raw_labels_unavailable"}],
    )


def write_invalid_input(output_dir, detail):
    write_status(output_dir, "invalid_input", detail, 0)
    with (output_dir / "benchmark-audit.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["status", "detail"])
        writer.writerow(["invalid_input", detail])
    write_metrics(output_dir / "benchmark-metrics.csv", [{"status": "invalid_input"}])


def write_audit(path, rows):
    columns = list(LABEL_COLUMNS) + [
        "baseline_score",
        "sht_score",
        "baseline_status",
        "sht_status",
        "gate_status",
        "gate_axis_choice",
        "gate_refinement_ok",
        "gate_mirror_ok",
        "gate_axis_stability_ok",
        "gate_convention_sign_ok",
        "gate_straight_control_ok",
        "gate_trajectory_adapter_ok",
        "gate_refinement_delta",
        "gate_mirror_error",
        "gate_axis_stability_delta",
        "gate_straight_control_max_k",
        "gate_straight_control_multipass_fraction",
        "gate_straight_control_resolution_delta",
        "gate_trajectory_source",
        "gate_reason",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def write_metrics(path, rows):
    columns = sorted({key for row in rows for key in row}) if rows else ["status"]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def write_status(output_dir, verdict, detail, row_count):
    (output_dir / "benchmark-status.md").write_text(
        f"# External plectoneme benchmark\n\n"
        f"- verdict: **{verdict}**\n"
        f"- validated rows: {row_count}\n"
        f"- detail: {detail}\n\n"
        "- source audit: `results/external-plectoneme-source-audit.csv`\n"
        "- trajectory audit: `results/external-trajectory-source-audit.csv`\n\n"
        "A valid comparison also requires an explicitly named relaxed/nicked control class and validated trajectory provenance (`trajectory_adapter_ok=true` plus a non-empty source) for every construct. A positive SHT verdict requires a held-out sequence split, passing refinement/mirror/axis-stability gates, and a bootstrap CI for `SHT − intrinsic-curvature baseline` whose lower bound is above zero. An explicit failed convention-sign audit is reported as `falsified_geometric_convention`; an explicit failed straight-DNA control audit is reported as `tube_model_limitation_gate_failure`.\n"
    )


def require_columns(actual, required, path):
    actual = set(actual or [])
    missing = [column for column in required if column not in actual]
    if missing:
        raise ValueError(f"{path}: missing columns {missing}")


def text(row, column, line):
    value = (row.get(column) or "").strip()
    if not value:
        raise ValueError(f"line {line}: empty {column}")
    return value


def boolean(row, column, line):
    value = text(row, column, line).lower()
    if value in {"true", "1", "yes", "pass", "passed"}:
        return True
    if value in {"false", "0", "no", "fail", "failed"}:
        return False
    raise ValueError(f"line {line}: {column} must be a boolean")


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


def integer(row, column, line):
    try:
        value = int(row.get(column) or "")
    except ValueError as error:
        raise ValueError(f"line {line}: {column} must be an integer") from error
    return value


if __name__ == "__main__":
    raise SystemExit(main())

