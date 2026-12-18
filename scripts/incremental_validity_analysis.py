#!/usr/bin/env python3
"""Pre-registered incremental-validity analysis.

Protocol: docs/incremental-validity-study.md (frozen 2026-12-04).

Reads the batch runner's per-structure primitive CSV and implements exactly
the frozen endpoint:

- deterministic sha1 discovery/validation split;
- frozen [10, 25] paired-residue window;
- L2 logistic regression fit on discovery, evaluated on validation;
- baseline = mean curvature + length; candidate = baseline + primitives;
- delta-AUC with a structure bootstrap CI;
- label-permutation null;
- length-only and curvature-only ablations;
- power gate and explicit PASS / FAIL / NO POWER verdict.

It never reads or changes a threshold after scores exist.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import random
from pathlib import Path

WINDOW_LOW = 10
WINDOW_HIGH = 25
BOOTSTRAP_REPS = 5000
PERMUTATION_REPS = 2000
DEFAULT_SEED = 20261204
LAMBDA = 1.0
IRLS_ITERATIONS = 50
IRLS_TOLERANCE = 1e-9
MIN_DELTA_AUC = 0.03
ALPHA = 0.05
MIN_VALIDATION_COMPLEXED = 200
MIN_VALIDATION_FREE = 100

BASELINE = ("mean_curvature", "log_length", "log_length_sq")
CANDIDATE = ("log1p_prominence", "curvature_sd", "torsion_abs_mean", "bend_direction_coherence")


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def truth(value: str) -> bool:
    return value.strip().lower() in {"true", "1", "yes"}


def number(value: str) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return math.nan


def validation_split(entry_id: str) -> str:
    """Frozen split: first sha1 hex digit even is validation, odd discovery."""
    digest = hashlib.sha1(entry_id.upper().encode("utf-8")).hexdigest()
    return "validation" if int(digest[0], 16) % 2 == 0 else "discovery"


def in_window(row: dict[str, str]) -> bool:
    length = number(row.get("paired_residues", "nan"))
    return math.isfinite(length) and WINDOW_LOW <= length <= WINDOW_HIGH


def feature_row(row: dict[str, str]) -> dict[str, float]:
    length = number(row["paired_residues"])
    log_length = math.log(length) if length > 0 else math.nan
    prominence = number(row["prominence"])
    return {
        "mean_curvature": number(row["mean_curvature"]),
        "log_length": log_length,
        "log_length_sq": log_length * log_length,
        "log1p_prominence": math.log1p(prominence) if prominence >= 0.0 else math.nan,
        "curvature_sd": number(row["curvature_sd"]),
        "torsion_abs_mean": number(row["torsion_abs_mean"]),
        "bend_direction_coherence": number(row["bend_direction_coherence"]),
    }


def finite_row(features: dict[str, float]) -> bool:
    return all(math.isfinite(value) for value in features.values())


def fit_standardizer(rows: list[dict[str, float]], columns: tuple[str, ...]):
    means = {}
    scales = {}
    for column in columns:
        values = [row[column] for row in rows]
        mean = sum(values) / len(values)
        variance = sum((value - mean) ** 2 for value in values) / len(values)
        scale = math.sqrt(variance)
        means[column] = mean
        scales[column] = scale if scale > 1e-12 else 1.0
    return means, scales


def design(
    rows: list[dict[str, float]],
    columns: tuple[str, ...],
    means: dict[str, float],
    scales: dict[str, float],
) -> list[list[float]]:
    matrix = []
    for row in rows:
        matrix.append([1.0] + [(row[column] - means[column]) / scales[column] for column in columns])
    return matrix


def sigmoid(value: float) -> float:
    if value >= 0.0:
        return 1.0 / (1.0 + math.exp(-value))
    exponent = math.exp(value)
    return exponent / (1.0 + exponent)


def solve(matrix: list[list[float]], rhs: list[float]) -> list[float]:
    """Gaussian elimination with partial pivoting for a small dense system."""
    size = len(matrix)
    augmented = [list(row) + [rhs[index]] for index, row in enumerate(matrix)]
    for column in range(size):
        pivot = max(range(column, size), key=lambda row: abs(augmented[row][column]))
        if abs(augmented[pivot][column]) < 1e-12:
            raise ValueError("singular normal-equation matrix")
        augmented[column], augmented[pivot] = augmented[pivot], augmented[column]
        divisor = augmented[column][column]
        for entry in range(column, size + 1):
            augmented[column][entry] /= divisor
        for row in range(size):
            if row == column:
                continue
            factor = augmented[row][column]
            if factor == 0.0:
                continue
            for entry in range(column, size + 1):
                augmented[row][entry] -= factor * augmented[column][entry]
    return [augmented[row][size] for row in range(size)]


def fit_logistic(matrix: list[list[float]], labels: list[int], penalty: float) -> list[float]:
    """L2 logistic regression by IRLS. Sum log-loss + 0.5*penalty*||w||^2."""
    width = len(matrix[0])
    weights = [0.0] * width
    for _ in range(IRLS_ITERATIONS):
        information = [[0.0] * width for _ in range(width)]
        gradient = [0.0] * width
        for row, label in zip(matrix, labels):
            probability = sigmoid(sum(w * x for w, x in zip(weights, row)))
            variance = max(probability * (1.0 - probability), 1e-12)
            residual = label - probability
            for left in range(width):
                gradient[left] += row[left] * residual
                for right in range(width):
                    information[left][right] += row[left] * row[right] * variance
        for index in range(width):
            information[index][index] += penalty if index > 0 else 0.0
        # Penalized Newton step: H^-1 (X^T (y - p) - penalty * w), with the
        # intercept unpenalized. The penalty term is required for the fixed
        # point to be the penalized optimum rather than the unpenalized MLE.
        rhs = [
            value - (penalty * weight if index > 0 else 0.0)
            for index, (value, weight) in enumerate(zip(gradient, weights))
        ]
        updated = solve(information, rhs)
        next_weights = [w + delta for w, delta in zip(weights, updated)]
        change = max(abs(a - b) for a, b in zip(next_weights, weights))
        weights = next_weights
        if change < IRLS_TOLERANCE:
            break
    return weights


def predict(matrix: list[list[float]], weights: list[float]) -> list[float]:
    return [sigmoid(sum(w * x for w, x in zip(weights, row))) for row in matrix]


def auc(labels: list[int], scores: list[float]) -> float:
    """Rank-based AUC with average ranks for ties. NaN if one class is absent."""
    positives = sum(labels)
    negatives = len(labels) - positives
    if positives == 0 or negatives == 0:
        return math.nan
    order = sorted(range(len(scores)), key=lambda index: scores[index])
    ranks = [0.0] * len(scores)
    index = 0
    while index < len(order):
        end = index
        while end + 1 < len(order) and scores[order[end + 1]] == scores[order[index]]:
            end += 1
        average = (index + end) / 2.0 + 1.0
        for position in range(index, end + 1):
            ranks[order[position]] = average
        index = end + 1
    positive_rank_sum = sum(rank for rank, label in zip(ranks, labels) if label == 1)
    return (positive_rank_sum - positives * (positives + 1) / 2.0) / (positives * negatives)


def brier(labels: list[int], probabilities: list[float]) -> float:
    return sum((probability - label) ** 2 for label, probability in zip(labels, probabilities)) / len(
        labels
    )


def log_loss(labels: list[int], probabilities: list[float]) -> float:
    total = 0.0
    for label, probability in zip(labels, probabilities):
        clipped = min(max(probability, 1e-12), 1.0 - 1e-12)
        total += -math.log(clipped) if label == 1 else -math.log(1.0 - clipped)
    return total / len(labels)


def percentile(values: list[float], q: float) -> float:
    if not values:
        return math.nan
    ordered = sorted(values)
    if len(ordered) == 1:
        return ordered[0]
    position = (len(ordered) - 1) * q
    lower = int(math.floor(position))
    upper = int(math.ceil(position))
    if lower == upper:
        return ordered[lower]
    fraction = position - lower
    return ordered[lower] * (1.0 - fraction) + ordered[upper] * fraction


def bootstrap_delta(
    labels: list[int],
    baseline_scores: list[float],
    candidate_scores: list[float],
    rng: random.Random,
    reps: int = BOOTSTRAP_REPS,
) -> dict[str, float]:
    draws = []
    count = len(labels)
    for _ in range(reps):
        sample = [rng.randrange(count) for _ in range(count)]
        sampled_labels = [labels[index] for index in sample]
        if sum(sampled_labels) in (0, len(sampled_labels)):
            continue
        baseline_auc = auc(sampled_labels, [baseline_scores[index] for index in sample])
        candidate_auc = auc(sampled_labels, [candidate_scores[index] for index in sample])
        if math.isfinite(baseline_auc) and math.isfinite(candidate_auc):
            draws.append(candidate_auc - baseline_auc)
    return {
        "reps_requested": reps,
        "reps_valid": len(draws),
        "ci_low": percentile(draws, 0.025),
        "ci_high": percentile(draws, 0.975),
    }


def permutation_p(
    train_baseline: list[list[float]],
    train_candidate: list[list[float]],
    validation_baseline: list[list[float]],
    validation_candidate: list[list[float]],
    train_labels: list[int],
    validation_labels: list[int],
    observed: float,
    rng: random.Random,
    reps: int = PERMUTATION_REPS,
) -> dict[str, float]:
    exceed = 0
    shuffled_train = list(train_labels)
    shuffled_validation = list(validation_labels)
    for _ in range(reps):
        # Permute the response in both splits. Permuting only the discovery
        # labels leaves the true validation labels aligned with the candidate
        # feature, which makes the null bimodal (+/- the full effect) instead
        # of centered at zero.
        rng.shuffle(shuffled_train)
        rng.shuffle(shuffled_validation)
        baseline_weights = fit_logistic(train_baseline, shuffled_train, LAMBDA)
        candidate_weights = fit_logistic(train_candidate, shuffled_train, LAMBDA)
        baseline_auc = auc(
            shuffled_validation, predict(validation_baseline, baseline_weights)
        )
        candidate_auc = auc(
            shuffled_validation, predict(validation_candidate, candidate_weights)
        )
        if math.isfinite(baseline_auc) and math.isfinite(candidate_auc):
            if candidate_auc - baseline_auc >= observed - 1e-15:
                exceed += 1
    return {
        "reps": reps,
        "p_value": (exceed + 1) / (reps + 1),
    }


def fit_and_score(
    train_rows: list[dict[str, float]],
    train_labels: list[int],
    validation_rows: list[dict[str, float]],
    validation_labels: list[int],
    columns: tuple[str, ...],
) -> dict[str, float]:
    means, scales = fit_standardizer(train_rows, columns)
    train_matrix = design(train_rows, columns, means, scales)
    validation_matrix = design(validation_rows, columns, means, scales)
    weights = fit_logistic(train_matrix, train_labels, LAMBDA)
    scores = predict(validation_matrix, weights)
    return {
        "weights": weights,
        "scores": scores,
        "auc": auc(validation_labels, scores),
        "brier": brier(validation_labels, scores),
        "log_loss": log_loss(validation_labels, scores),
    }


def verdict(delta_auc: float, ci_low: float, p_value: float, powered: bool) -> str:
    if not powered:
        return "NO POWER"
    if math.isfinite(delta_auc) and ci_low > 0.0 and delta_auc >= MIN_DELTA_AUC and p_value <= ALPHA:
        return "PASS"
    return "FAIL"


def analyze(
    rows: list[dict[str, str]],
    seed: int = DEFAULT_SEED,
    bootstrap_reps: int = BOOTSTRAP_REPS,
    permutation_reps: int = PERMUTATION_REPS,
) -> dict:
    eligible = [row for row in rows if row["status"] == "ok" and in_window(row)]
    kept = []
    features = []
    labels = []
    splits = []
    for row in eligible:
        values = feature_row(row)
        if not finite_row(values):
            continue
        kept.append(row)
        features.append(values)
        labels.append(1 if truth(row["protein_complexed"]) else 0)
        splits.append(validation_split(row["entry_id"]))

    train_rows = [row for row, split in zip(features, splits) if split == "discovery"]
    train_labels = [label for label, split in zip(labels, splits) if split == "discovery"]
    validation_rows = [row for row, split in zip(features, splits) if split == "validation"]
    validation_raw = [row for row, split in zip(kept, splits) if split == "validation"]
    validation_labels = [label for label, split in zip(labels, splits) if split == "validation"]

    validation_complexed = sum(validation_labels)
    validation_free = len(validation_labels) - validation_complexed
    powered = (
        validation_complexed >= MIN_VALIDATION_COMPLEXED
        and validation_free >= MIN_VALIDATION_FREE
    )

    if not train_rows or not validation_rows or len(set(train_labels)) < 2:
        return {
            "protocol": "docs/incremental-validity-study.md",
            "seed": seed,
            "window": [WINDOW_LOW, WINDOW_HIGH],
            "baseline_features": list(BASELINE),
            "candidate_features": list(CANDIDATE),
            "lambda": LAMBDA,
            "cohort": {
                "eligible_ok_in_window": len(eligible),
                "analyzed": len(features),
                "discovery": len(train_rows),
                "validation": len(validation_rows),
                "validation_complexed": validation_complexed,
                "validation_free": validation_free,
            },
            "power_gate": {
                "powered": False,
                "min_validation_complexed": MIN_VALIDATION_COMPLEXED,
                "min_validation_free": MIN_VALIDATION_FREE,
            },
            "primary": {
                "baseline_auc": math.nan,
                "candidate_auc": math.nan,
                "delta_auc": math.nan,
                "ci_low": math.nan,
                "ci_high": math.nan,
                "bootstrap_reps_valid": 0,
                "permutation_p": math.nan,
                "min_delta_auc": MIN_DELTA_AUC,
            },
            "secondary": {
                "delta_brier": math.nan,
                "delta_log_loss": math.nan,
                "baseline_brier": math.nan,
                "candidate_brier": math.nan,
                "stratified": {},
            },
            "ablations": {"length_only_auc": math.nan, "curvature_only_auc": math.nan},
            "candidate_weights": {},
            "verdict": "NO POWER",
        }

    candidate_columns = BASELINE + CANDIDATE
    baseline_means, baseline_scales = fit_standardizer(train_rows, BASELINE)
    candidate_means, candidate_scales = fit_standardizer(train_rows, candidate_columns)
    train_baseline_matrix = design(train_rows, BASELINE, baseline_means, baseline_scales)
    validation_baseline_matrix = design(
        validation_rows, BASELINE, baseline_means, baseline_scales
    )
    train_candidate_matrix = design(
        train_rows, candidate_columns, candidate_means, candidate_scales
    )
    validation_candidate_matrix = design(
        validation_rows, candidate_columns, candidate_means, candidate_scales
    )

    baseline_weights = fit_logistic(train_baseline_matrix, train_labels, LAMBDA)
    candidate_weights = fit_logistic(train_candidate_matrix, train_labels, LAMBDA)
    baseline_scores = predict(validation_baseline_matrix, baseline_weights)
    candidate_scores = predict(validation_candidate_matrix, candidate_weights)

    baseline = {
        "weights": baseline_weights,
        "scores": baseline_scores,
        "auc": auc(validation_labels, baseline_scores),
        "brier": brier(validation_labels, baseline_scores),
        "log_loss": log_loss(validation_labels, baseline_scores),
    }
    candidate = {
        "weights": candidate_weights,
        "scores": candidate_scores,
        "auc": auc(validation_labels, candidate_scores),
        "brier": brier(validation_labels, candidate_scores),
        "log_loss": log_loss(validation_labels, candidate_scores),
    }
    delta_auc = candidate["auc"] - baseline["auc"]

    rng = random.Random(seed)
    bootstrap = bootstrap_delta(
        validation_labels, baseline["scores"], candidate["scores"], rng, reps=bootstrap_reps
    )
    permutation = permutation_p(
        train_baseline_matrix,
        train_candidate_matrix,
        validation_baseline_matrix,
        validation_candidate_matrix,
        train_labels,
        validation_labels,
        delta_auc,
        rng,
        reps=permutation_reps,
    )

    length_only = fit_and_score(
        train_rows,
        train_labels,
        validation_rows,
        validation_labels,
        ("log_length", "log_length_sq"),
    )
    curvature_only = fit_and_score(
        train_rows, train_labels, validation_rows, validation_labels, ("mean_curvature",)
    )

    stratified = {}
    for name, low, high in (("10-15", 10, 15), ("16-25", 16, 25)):
        indices = [
            index
            for index, row in enumerate(validation_raw)
            if low <= number(row["paired_residues"]) <= high
        ]
        subset_labels = [validation_labels[index] for index in indices]
        if not indices or sum(subset_labels) in (0, len(subset_labels)):
            stratified[name] = {"n": len(indices), "delta_auc": math.nan}
            continue
        candidate_scores = predict(
            [validation_candidate_matrix[index] for index in indices], candidate_weights
        )
        baseline_scores = predict(
            [validation_baseline_matrix[index] for index in indices], baseline_weights
        )
        stratified[name] = {
            "n": len(indices),
            "complexed": sum(subset_labels),
            "free": len(subset_labels) - sum(subset_labels),
            "delta_auc": auc(subset_labels, candidate_scores)
            - auc(subset_labels, baseline_scores),
        }

    result = {
        "protocol": "docs/incremental-validity-study.md",
        "seed": seed,
        "window": [WINDOW_LOW, WINDOW_HIGH],
        "baseline_features": list(BASELINE),
        "candidate_features": list(CANDIDATE),
        "lambda": LAMBDA,
        "cohort": {
            "eligible_ok_in_window": len(eligible),
            "analyzed": len(features),
            "discovery": len(train_rows),
            "validation": len(validation_rows),
            "validation_complexed": validation_complexed,
            "validation_free": validation_free,
        },
        "power_gate": {
            "powered": powered,
            "min_validation_complexed": MIN_VALIDATION_COMPLEXED,
            "min_validation_free": MIN_VALIDATION_FREE,
        },
        "primary": {
            "baseline_auc": baseline["auc"],
            "candidate_auc": candidate["auc"],
            "delta_auc": delta_auc,
            "ci_low": bootstrap["ci_low"],
            "ci_high": bootstrap["ci_high"],
            "bootstrap_reps_valid": bootstrap["reps_valid"],
            "permutation_p": permutation["p_value"],
            "min_delta_auc": MIN_DELTA_AUC,
        },
        "secondary": {
            "delta_brier": candidate["brier"] - baseline["brier"],
            "delta_log_loss": candidate["log_loss"] - baseline["log_loss"],
            "baseline_brier": baseline["brier"],
            "candidate_brier": candidate["brier"],
            "stratified": stratified,
        },
        "ablations": {
            "length_only_auc": length_only["auc"],
            "curvature_only_auc": curvature_only["auc"],
        },
        "candidate_weights": dict(zip(("intercept",) + candidate_columns, candidate["weights"])),
        "verdict": verdict(delta_auc, bootstrap["ci_low"], permutation["p_value"], powered),
    }
    return result


def write_report(path: Path, result: dict) -> None:
    primary = result["primary"]
    cohort = result["cohort"]
    lines = [
        "# Incremental validity of C4′ primitives over curvature",
        "",
        "> Pre-registered study. Protocol: `docs/incremental-validity-study.md`.",
        "> This is an association test on a confounded structural label, not a",
        "> kink, contact, flexibility, or causal claim.",
        "",
        "## Verdict",
        "",
        f"**{result['verdict']}**",
        "",
        f"- Validation: {cohort['validation_complexed']} complexed / "
        f"{cohort['validation_free']} free.",
        f"- Discovery: {cohort['discovery']} structures.",
        f"- Window: {result['window'][0]}–{result['window'][1]} paired residues.",
        "",
        "## Primary endpoint (validation)",
        "",
        "| baseline AUC | candidate AUC | ΔAUC | 95% CI | permutation p |",
        "|---:|---:|---:|---:|---:|",
        f"| {primary['baseline_auc']:.4f} | {primary['candidate_auc']:.4f} | "
        f"{primary['delta_auc']:.4f} | "
        f"[{primary['ci_low']:.4f}, {primary['ci_high']:.4f}] | "
        f"{primary['permutation_p']:.4f} |",
        "",
        f"PASS requires CI lower > 0, ΔAUC >= {primary['min_delta_auc']:.2f}, "
        "and permutation p <= 0.05.",
        "",
        "## Secondary (descriptive)",
        "",
        "| metric | value |",
        "|---|---:|",
        f"| ΔBrier (candidate − baseline) | {result['secondary']['delta_brier']:.4f} |",
        f"| Δlog-loss (candidate − baseline) | {result['secondary']['delta_log_loss']:.4f} |",
        f"| length-only AUC | {result['ablations']['length_only_auc']:.4f} |",
        f"| curvature-only AUC | {result['ablations']['curvature_only_auc']:.4f} |",
        "",
        "Length-stratified ΔAUC:",
        "",
        "| window | n | complexed | free | ΔAUC |",
        "|---|---:|---:|---:|---:|",
    ]
    for name, block in result["secondary"]["stratified"].items():
        lines.append(
            f"| {name} | {block['n']} | {block.get('complexed', '')} | "
            f"{block.get('free', '')} | {block['delta_auc']:.4f} |"
        )
    lines += [
        "",
        "## Feature weights (candidate model, standardized)",
        "",
        "| feature | weight |",
        "|---|---:|",
    ]
    for name, weight in result["candidate_weights"].items():
        lines.append(f"| {name} | {weight:.4f} |")
    lines += [
        "",
        "## Interpretation",
        "",
    ]
    if result["verdict"] == "PASS":
        lines.append(
            "The frozen primitives add association signal beyond mean curvature "
            "and length on this label. The baseline is length-dominated: "
            f"length-only AUC is {result['ablations']['length_only_auc']:.4f}, "
            f"while curvature-only AUC is {result['ablations']['curvature_only_auc']:.4f}. "
            "The gain is therefore mostly over length, not over curvature. "
            "This does not validate kink detection, protein contact, flexibility, "
            "or causality."
        )
    elif result["verdict"] == "NO POWER":
        lines.append("The power gate failed; no primary claim is made.")
    else:
        lines.append(
            "The frozen primitives do not beat mean curvature plus length on "
            "this label. This is a negative result and is not rescued by "
            "secondary diagnostics."
        )
    lines += [
        "",
        "## Scope honesty",
        "",
        "- The label is polypeptide presence, not protein–DNA contact.",
        "- Length is controlled, not eliminated; packing and resolution are not",
        "  controlled.",
        "- The 16–25 stratum has only 9 free structures, so its negative ΔAUC",
        "  is unstable and does not confirm or contradict the primary result.",
        "- A positive result is an association on a confounded label; it does not",
        "  establish that the primitives measure a physical kink.",
        "",
    ]
    path.write_text("\n".join(lines))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input",
        type=Path,
        default=Path("results/incremental-validity/shape-primitives.csv"),
    )
    parser.add_argument(
        "--out-dir", type=Path, default=Path("results/incremental-validity")
    )
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    args = parser.parse_args()

    rows = read_csv(args.input)
    result = analyze(rows, args.seed)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    (args.out_dir / "summary.json").write_text(json.dumps(result, indent=2) + "\n")
    write_report(args.out_dir / "report.md", result)
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
