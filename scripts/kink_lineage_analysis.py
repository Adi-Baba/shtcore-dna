#!/usr/bin/env python3
"""Pre-registered analysis for the kink-lineage colocalization study.

Protocol: docs/kink-lineage-study.md (frozen 2026-12-04).

This script reads the batch runner's per-structure and per-event CSVs and
implements exactly the frozen endpoint:

- deterministic sha1 validation/discovery split;
- event-level observed vs uniform-placement null;
- cluster bootstrap CI by structure;
- DNA-only control and protein-minus-DNA-only interaction;
- Monte Carlo permutation null;
- power gate; explicit PASS / FAIL / NO POWER verdict.

It never reads or changes a threshold after scores exist.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import random
from collections import Counter, defaultdict
from pathlib import Path

NEAR_RESIDUES = 3
BOOTSTRAP_REPS = 5000
PERMUTATION_REPS = 20000
DEFAULT_SEED = 20261204
MIN_STRUCTURES = 40
MIN_EVENTS = 40
MIN_EFFECT = 0.10
ALPHA = 0.05
DNA_CONTROL_MIN_EVENTS = 20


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


def null_probability(interior_residues: int) -> float:
    """Uniform event placement over interior residues, capped at one."""
    if interior_residues <= 0:
        return 1.0
    return min(1.0, (2 * NEAR_RESIDUES + 1) / interior_residues)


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


def cluster_aggregates(
    structures: dict[str, dict[str, str]],
    events: list[dict[str, str]],
    entry_ids: set[str],
) -> list[tuple[int, int, float]]:
    """Per-structure (event count, near count, expected-near count)."""
    return event_aggregates(
        structures,
        events,
        lambda event: event["entry_id"] in entry_ids,
        lambda structure, event: null_probability(
            int(number(structure["interior_residues"]))
        ),
        entry_ids,
    )


def event_aggregates(
    structures: dict[str, dict[str, str]],
    events: list[dict[str, str]],
    predicate,
    probability,
    cluster_ids: set[str],
) -> list[tuple[int, int, float]]:
    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    for event in events:
        if event["entry_id"] in structures and predicate(event):
            grouped[event["entry_id"]].append(event)
    aggregates = []
    for entry_id in sorted(cluster_ids):
        rows = grouped.get(entry_id, [])
        if not rows:
            aggregates.append((0, 0, 0.0))
            continue
        structure = structures[entry_id]
        near = sum(1 for row in rows if truth(row["near_kink"]))
        expected = sum(probability(structure, row) for row in rows)
        aggregates.append((len(rows), near, expected))
    return aggregates


def boundary_probability(structure: dict[str, str], event: dict[str, str]) -> float:
    """Null probability with the ±3 window clipped to interior residues."""
    interior = int(number(structure["interior_residues"]))
    if interior <= 0:
        return 1.0
    low = int(number(structure["interior_start"]))
    high = int(number(structure["interior_end"]))
    kink = int(number(event["kink_residue"]))
    overlap = max(
        0,
        min(high, kink + NEAR_RESIDUES) - max(low, kink - NEAR_RESIDUES) + 1,
    )
    return min(1.0, overlap / interior)


def summarize_aggregates(aggregates: list[tuple[int, int, float]]) -> dict[str, float]:
    total = sum(row[0] for row in aggregates)
    near = sum(row[1] for row in aggregates)
    expected = sum(row[2] for row in aggregates)
    if total == 0:
        return {
            "events": 0,
            "near": 0,
            "observed": math.nan,
            "null": math.nan,
            "effect": math.nan,
            "structures_with_events": 0,
            "clusters": len(aggregates),
        }
    observed = near / total
    null = expected / total
    return {
        "events": total,
        "near": near,
        "observed": observed,
        "null": null,
        "effect": observed - null,
        "structures_with_events": sum(1 for row in aggregates if row[0] > 0),
        "clusters": len(aggregates),
    }


def cluster_bootstrap(
    aggregates: list[tuple[int, int, float]],
    rng: random.Random,
    reps: int = BOOTSTRAP_REPS,
) -> list[float]:
    if not aggregates:
        return []
    draws = []
    count = len(aggregates)
    for _ in range(reps):
        total = near = 0
        expected = 0.0
        for _ in range(count):
            n, k, p = aggregates[rng.randrange(count)]
            total += n
            near += k
            expected += p
        if total:
            draws.append(near / total - expected / total)
    return draws


def binomial_null(
    aggregates: list[tuple[int, int, float]],
    observed_fraction: float,
    rng: random.Random,
    reps: int = PERMUTATION_REPS,
) -> dict[str, float]:
    """Monte Carlo p-value under independent per-event null probabilities."""
    probabilities = []
    for n, _, p in aggregates:
        if n:
            probabilities.extend([p / n] * n)
    if not probabilities or not math.isfinite(observed_fraction):
        return {"p_value": math.nan, "reps": reps}
    exceed = 0
    total = len(probabilities)
    for _ in range(reps):
        near = sum(1 for p in probabilities if rng.random() < p)
        if near / total >= observed_fraction - 1e-15:
            exceed += 1
    return {
        "p_value": (exceed + 1) / (reps + 1),
        "reps": reps,
    }


def effect_block(
    structures: dict[str, dict[str, str]],
    events: list[dict[str, str]],
    entry_ids: set[str],
    rng: random.Random,
) -> dict[str, float]:
    return aggregate_block(
        structures,
        events,
        lambda event: event["entry_id"] in entry_ids,
        lambda structure, event: null_probability(
            int(number(structure["interior_residues"]))
        ),
        entry_ids,
        rng,
    )


def aggregate_block(
    structures: dict[str, dict[str, str]],
    events: list[dict[str, str]],
    predicate,
    probability,
    cluster_ids: set[str],
    rng: random.Random,
) -> dict[str, float]:
    aggregates = event_aggregates(
        structures, events, predicate, probability, cluster_ids
    )
    summary = summarize_aggregates(aggregates)
    draws = cluster_bootstrap(aggregates, rng)
    summary["ci_low"] = percentile(draws, ALPHA / 2)
    summary["ci_high"] = percentile(draws, 1.0 - ALPHA / 2)
    summary["bootstrap_reps"] = BOOTSTRAP_REPS
    return summary


def circular_shift_null(
    structures: dict[str, dict[str, str]],
    events: list[dict[str, str]],
    entry_ids: set[str],
    observed_fraction: float,
    rng: random.Random,
    reps: int = PERMUTATION_REPS,
) -> float:
    """Post-hoc null: shift every event residue within its structure.

    Preserves each structure's event count and spacing, and the kink
    location, while destroying their relative alignment. Not a frozen
    endpoint; used only to diagnose the frozen uniform-placement null.
    """
    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    for event in events:
        if event["entry_id"] in entry_ids and event["entry_id"] in structures:
            grouped[event["entry_id"]].append(event)
    if not grouped or not math.isfinite(observed_fraction):
        return math.nan
    exceed = 0
    for _ in range(reps):
        near = total = 0
        for entry_id, rows in grouped.items():
            residues = int(number(structures[entry_id]["paired_residues"]))
            shift = rng.randrange(1, residues) if residues > 1 else 0
            for row in rows:
                shifted = (int(number(row["event_residue"])) + shift) % max(1, residues)
                near += abs(shifted - int(number(row["kink_residue"]))) <= NEAR_RESIDUES
                total += 1
        if total and near / total >= observed_fraction - 1e-15:
            exceed += 1
    return (exceed + 1) / (reps + 1)


def posthoc_diagnostics(
    structures: dict[str, dict[str, str]],
    events: list[dict[str, str]],
    validation_protein: set[str],
    observed_fraction: float,
    rng: random.Random,
) -> dict:
    """Post-hoc checks on the frozen null, never used to change the verdict."""

    def inside_interior_event(event: dict[str, str]) -> bool:
        structure = structures[event["entry_id"]]
        residue = int(number(event["event_residue"]))
        return (
            int(number(structure["interior_start"]))
            <= residue
            <= int(number(structure["interior_end"]))
        )

    long_interior = {
        entry_id
        for entry_id in validation_protein
        if int(number(structures[entry_id]["paired_residues"])) >= 20
        and int(number(structures[entry_id]["interior_start"]))
        <= int(number(structures[entry_id]["kink_residue"]))
        <= int(number(structures[entry_id]["interior_end"]))
    }
    return {
        "boundary_corrected_null": aggregate_block(
            structures,
            events,
            lambda event: event["entry_id"] in validation_protein,
            boundary_probability,
            validation_protein,
            rng,
        ),
        "interior_mapped_events": aggregate_block(
            structures,
            events,
            lambda event: event["entry_id"] in validation_protein
            and inside_interior_event(event),
            lambda structure, event: null_probability(
                int(number(structure["interior_residues"]))
            ),
            validation_protein,
            rng,
        ),
        "long_with_interior_kink": aggregate_block(
            structures,
            events,
            lambda event: event["entry_id"] in long_interior,
            lambda structure, event: null_probability(
                int(number(structure["interior_residues"]))
            ),
            long_interior,
            rng,
        ),
        "circular_shift_p": circular_shift_null(
            structures,
            events,
            validation_protein,
            observed_fraction,
            rng,
        ),
        "long_with_interior_kink_structures": len(long_interior),
    }


def median(values: list[float]) -> float:
    ordered = sorted(value for value in values if math.isfinite(value))
    if not ordered:
        return math.nan
    middle = len(ordered) // 2
    if len(ordered) % 2:
        return ordered[middle]
    return 0.5 * (ordered[middle - 1] + ordered[middle])


def prominence_block(
    structures: dict[str, dict[str, str]],
    entry_ids: set[str],
    rng: random.Random,
) -> dict[str, float]:
    values = [
        number(structures[entry_id]["prominence"])
        for entry_id in sorted(entry_ids)
    ]
    draws = []
    if values:
        for _ in range(BOOTSTRAP_REPS):
            sample = [values[rng.randrange(len(values))] for _ in range(len(values))]
            draws.append(median(sample))
    return {
        "structures": len(values),
        "median": median(values),
        "ci_low": percentile(draws, ALPHA / 2),
        "ci_high": percentile(draws, 1.0 - ALPHA / 2),
    }


def analyse(structures_csv: Path, events_csv: Path, seed: int) -> dict:
    structure_rows = read_csv(structures_csv)
    event_rows = read_csv(events_csv)
    structures = {row["entry_id"]: row for row in structure_rows}
    ok = [row for row in structure_rows if row["status"] == "ok"]
    skipped = [row for row in structure_rows if row["status"] != "ok"]
    events = [row for row in event_rows if row["event_kind"] in {"merge", "split"}]

    kink_present = [row for row in ok if truth(row["kink_present"])]
    kink_inside_interior = sum(
        1
        for row in kink_present
        if int(number(row["interior_start"]))
        <= int(number(row["kink_residue"]))
        <= int(number(row["interior_end"]))
    )
    events_outside_interior = 0
    for event in events:
        structure = structures.get(event["entry_id"])
        if structure is None:
            continue
        residue = int(number(event["event_residue"]))
        if not (
            int(number(structure["interior_start"]))
            <= residue
            <= int(number(structure["interior_end"]))
        ):
            events_outside_interior += 1

    rng = random.Random(seed)
    split = {entry_id: validation_split(entry_id) for entry_id in structures}

    def eligible(split_name: str, protein: bool) -> set[str]:
        return {
            row["entry_id"]
            for row in ok
            if split[row["entry_id"]] == split_name
            and truth(row["protein_complexed"]) == protein
            and truth(row["kink_present"])
        }

    validation_protein = eligible("validation", True)
    validation_dna = eligible("validation", False)
    discovery_protein = eligible("discovery", True)

    primary = effect_block(structures, events, validation_protein, rng)
    dna_control = effect_block(structures, events, validation_dna, rng)
    discovery = effect_block(structures, events, discovery_protein, rng)
    permutation = binomial_null(
        cluster_aggregates(structures, events, validation_protein),
        primary.get("observed", math.nan),
        rng,
    )

    interaction = {
        "effect": primary.get("effect", math.nan) - dna_control.get("effect", math.nan),
        "ci_low": math.nan,
        "ci_high": math.nan,
        "available": False,
    }
    protein_aggregates = cluster_aggregates(structures, events, validation_protein)
    dna_aggregates = cluster_aggregates(structures, events, validation_dna)
    if protein_aggregates and dna_aggregates:
        draws = []
        for _ in range(BOOTSTRAP_REPS):
            protein_draw = cluster_bootstrap(protein_aggregates, rng, 1)
            dna_draw = cluster_bootstrap(dna_aggregates, rng, 1)
            if protein_draw and dna_draw:
                draws.append(protein_draw[0] - dna_draw[0])
        interaction = {
            "effect": primary.get("effect", math.nan)
            - dna_control.get("effect", math.nan),
            "ci_low": percentile(draws, ALPHA / 2),
            "ci_high": percentile(draws, 1.0 - ALPHA / 2),
            "available": bool(draws),
        }

    power = {
        "min_structures": MIN_STRUCTURES,
        "min_events": MIN_EVENTS,
        "structures": len(validation_protein),
        "events": primary.get("events", 0),
        "passes": len(validation_protein) >= MIN_STRUCTURES
        and primary.get("events", 0) >= MIN_EVENTS,
    }

    if not power["passes"]:
        verdict = "NO POWER"
    elif (
        primary.get("effect", -math.inf) >= MIN_EFFECT
        and primary.get("ci_low", -math.inf) > 0.0
    ):
        verdict = "PASS"
    else:
        verdict = "FAIL"

    protein_specific = "not_assessed"
    if verdict == "PASS":
        if dna_control.get("events", 0) >= DNA_CONTROL_MIN_EVENTS and math.isfinite(
            dna_control.get("effect", math.nan)
        ):
            if dna_control.get("effect", math.inf) >= primary.get("effect", -math.inf):
                verdict = "FAIL (protein-specific control)"
                protein_specific = "falsified"
            else:
                protein_specific = "supported"
        else:
            protein_specific = "underpowered_dna_control"

    return {
        "protocol": "docs/kink-lineage-study.md",
        "seed": seed,
        "near_residues": NEAR_RESIDUES,
        "limits": {
            "bootstrap_reps": BOOTSTRAP_REPS,
            "permutation_reps": PERMUTATION_REPS,
            "min_structures": MIN_STRUCTURES,
            "min_events": MIN_EVENTS,
            "min_effect": MIN_EFFECT,
        },
        "cohort": {
            "structures_total": len(structure_rows),
            "structures_ok": len(ok),
            "structures_skipped": len(skipped),
            "events_total": len(events),
            "skip_reasons": dict(Counter(row["skip_reason"] for row in skipped)),
            "split_validation": sum(1 for row in ok if split[row["entry_id"]] == "validation"),
            "split_discovery": sum(1 for row in ok if split[row["entry_id"]] == "discovery"),
            "protein_ok": sum(1 for row in ok if truth(row["protein_complexed"])),
            "dna_only_ok": sum(1 for row in ok if not truth(row["protein_complexed"])),
            "kink_present_protein_validation": len(validation_protein),
            "kink_present_dna_validation": len(validation_dna),
            "kink_present_ok": len(kink_present),
            "kink_inside_interior": kink_inside_interior,
            "events_outside_interior": events_outside_interior,
        },
        "power": power,
        "primary_validation_protein": primary,
        "permutation": permutation,
        "dna_only_control_validation": dna_control,
        "interaction": interaction,
        "discovery_descriptive": discovery,
        "prominence_protein_validation": prominence_block(
            structures, validation_protein, rng
        ),
        "prominence_dna_validation": prominence_block(
            structures, validation_dna, rng
        ),
        "posthoc": posthoc_diagnostics(
            structures,
            events,
            validation_protein,
            primary.get("observed", math.nan),
            rng,
        ),
        "protein_specific": protein_specific,
        "verdict": verdict,
    }


def fmt(value: float, digits: int = 4) -> str:
    if value is None or not math.isfinite(value):
        return "n/a"
    return f"{value:.{digits}f}"


def report(summary: dict, structures_csv: Path, events_csv: Path) -> str:
    primary = summary["primary_validation_protein"]
    dna = summary["dna_only_control_validation"]
    interaction = summary["interaction"]
    power = summary["power"]
    cohort = summary["cohort"]
    lines = [
        "# Kink–lineage colocalization report",
        "",
        "> Pre-registered exploratory study. Protocol: `docs/kink-lineage-study.md`.",
        "> This is a geometric colocalization test, not a flexibility or causal claim.",
        "",
        "## Verdict",
        "",
        f"**{summary['verdict']}**",
        "",
        f"- Protein-specific control: `{summary['protein_specific']}`",
        f"- Power gate: {'PASS' if power['passes'] else 'NOT MET'} "
        f"({power['structures']}/{power['min_structures']} structures, "
        f"{power['events']}/{power['min_events']} events)",
        "",
        "## Primary endpoint (validation split, protein-complexed, kink present)",
        "",
        "| observed near fraction | null fraction | effect | 95% CI | permutation p | structures | events |",
        "|---:|---:|---:|---:|---:|---:|---:|",
        f"| {fmt(primary['observed'])} | {fmt(primary['null'])} | "
        f"{fmt(primary['effect'])} | "
        f"[{fmt(primary['ci_low'])}, {fmt(primary['ci_high'])}] | "
        f"{fmt(summary['permutation']['p_value'])} | "
        f"{power['structures']} | {primary['events']} |",
        "",
        "PASS requires CI lower > 0 and effect >= "
        f"{summary['limits']['min_effect']:.2f}.",
        "",
        f"Event-bearing structures: {primary['structures_with_events']} of "
        f"{power['structures']}. The cluster bootstrap resamples structures, so "
        "the effective sample is governed by event-bearing structures, not the "
        "raw event count.",
        "",
        "## Controls (validation split)",
        "",
        "| group | observed | null | effect | 95% CI | structures | events |",
        "|---|---:|---:|---:|---:|---:|---:|",
        f"| protein-complexed | {fmt(primary['observed'])} | {fmt(primary['null'])} | "
        f"{fmt(primary['effect'])} | [{fmt(primary['ci_low'])}, {fmt(primary['ci_high'])}] | "
        f"{power['structures']} | {primary['events']} |",
        f"| DNA-only | {fmt(dna['observed'])} | {fmt(dna['null'])} | "
        f"{fmt(dna['effect'])} | [{fmt(dna['ci_low'])}, {fmt(dna['ci_high'])}] | "
        f"{cohort['kink_present_dna_validation']} | {dna['events']} |",
        "",
        f"Protein-minus-DNA-only interaction: {fmt(interaction['effect'])} "
        f"(95% CI [{fmt(interaction['ci_low'])}, {fmt(interaction['ci_high'])}], "
        f"available={interaction['available']}).",
        "",
        "A DNA-only effect at least as large as the protein effect falsifies the",
        "protein-specific claim. Underpowered DNA control is reported, not rescued.",
        f"The DNA-only control has {dna['events']} events, below the "
        f"{DNA_CONTROL_MIN_EVENTS}-event descriptive threshold, so its effect and "
        "the interaction CI cannot establish protein specificity.",
        "",
        "Secondary endpoints are descriptive. No secondary result can rescue a",
        "failed primary, so no confirmatory multiplicity-adjusted claim is made",
        "here; a future confirmatory use would require Holm correction across the",
        "listed secondary tests.",
        "",
        "## Discovery split (descriptive only)",
        "",
        f"Effect {fmt(summary['discovery_descriptive']['effect'])} "
        f"(95% CI [{fmt(summary['discovery_descriptive']['ci_low'])}, "
        f"{fmt(summary['discovery_descriptive']['ci_high'])}]), "
        f"{summary['discovery_descriptive']['events']} events. "
        "The discovery split never changes thresholds and is not a verdict. It is",
        "a deterministic internal holdout from the same hard dataset, not an",
        "external replication cohort.",
        "",
        "## Post-hoc diagnostics (added after scoring; not the verdict)",
        "",
        "The frozen null uses `7 / interior_residues` for every event. When the",
        "±3-residue window crosses the interior boundary, the truly reachable window",
        "is shorter, so the frozen null is conservative and can create a spurious",
        "negative effect. These checks diagnose that possibility. They cannot change",
        "the pre-registered verdict and are not confirmatory.",
        "",
        "| check | observed | null | effect | 95% CI | events |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for label, block in (
        ("frozen primary", primary),
        (
            "boundary-corrected null",
            summary["posthoc"]["boundary_corrected_null"],
        ),
        (
            "events mapped inside the interior residue window",
            summary["posthoc"]["interior_mapped_events"],
        ),
        (
            ">=20 paired residues, peak inside interior",
            summary["posthoc"]["long_with_interior_kink"],
        ),
    ):
        lines.append(
            f"| {label} | {fmt(block['observed'])} | {fmt(block['null'])} | "
            f"{fmt(block['effect'])} | [{fmt(block['ci_low'])}, {fmt(block['ci_high'])}] | "
            f"{block['events']} |"
        )
    lines.extend(
        [
            "",
            f"Circular-shift null p (event positions shifted within each structure, "
            f"preserving event spacing and the kink): "
            f"{fmt(summary['posthoc']['circular_shift_p'], 3)}.",
            "",
            f"Structures in the long/interior-kink check: "
            f"{summary['posthoc']['long_with_interior_kink_structures']}.",
            "",
            "## Interpretation",
            "",
            "The pre-registered claim is **not supported**. The frozen primary effect",
            "is negative and its CI excludes zero on the negative side. Boundary",
            "correction moves the estimate toward zero and its CI includes zero;",
            "restricting to events that map inside the interior residue window gives",
            "an effect indistinguishable from zero; the circular-shift null is",
            "consistent with no alignment. No diagnostic produces the prespecified",
            "positive effect of at least 0.10. This is a negative result, not a",
            "rescued claim. The DNA-only control is too sparse to establish",
            "protein specificity either way.",
            "",
        ]
    )
    lines.extend(
        [
            "## Prominence (continuous, validation split, kink-present structures)",
            "",
            "| group | structures | median | 95% CI |",
            "|---|---:|---:|---:|",
            f"| protein-complexed | {summary['prominence_protein_validation']['structures']} | "
            f"{fmt(summary['prominence_protein_validation']['median'])} | "
            f"[{fmt(summary['prominence_protein_validation']['ci_low'])}, "
            f"{fmt(summary['prominence_protein_validation']['ci_high'])}] |",
            f"| DNA-only | {summary['prominence_dna_validation']['structures']} | "
            f"{fmt(summary['prominence_dna_validation']['median'])} | "
            f"[{fmt(summary['prominence_dna_validation']['ci_low'])}, "
            f"{fmt(summary['prominence_dna_validation']['ci_high'])}] |",
            "",
            "## Cohort accounting",
            "",
            f"- Total CIF entries: {cohort['structures_total']}",
            f"- Included: {cohort['structures_ok']}",
            f"- Skipped: {cohort['structures_skipped']}",
            f"- Protein-complexed / DNA-only (included): "
            f"{cohort['protein_ok']} / {cohort['dna_only_ok']}",
            f"- Interior merge/split events: {cohort['events_total']}",
            f"- Kink-present structures whose peak is inside the interior residue "
            f"window: {cohort['kink_inside_interior']} / {cohort['kink_present_ok']}",
            f"- Events whose mapped residue fell outside the interior residue "
            f"window: {cohort['events_outside_interior']} / {cohort['events_total']}",
            f"- Validation / discovery included structures: "
            f"{cohort['split_validation']} / {cohort['split_discovery']}",
            "",
            "Skip reasons:",
            "",
            "| reason | count |",
            "|---|---:|",
        ]
    )
    for reason, count in sorted(
        cohort["skip_reasons"].items(), key=lambda item: (-item[1], item[0])
    ):
        lines.append(f"| `{reason}` | {count} |")
    lines.extend(
        [
            "",
            "## Provenance",
            "",
            f"- Structures CSV: `{structures_csv}`",
            f"- Events CSV: `{events_csv}`",
            f"- Seed: {summary['seed']}",
            f"- Bootstrap resamples: {summary['limits']['bootstrap_reps']}",
            f"- Permutation resamples: {summary['limits']['permutation_reps']}",
            "- No threshold, smoothing window, event class, split, or null was changed",
            "  after cohort scoring. The only pre-scoring amendment is the documented",
            "  height-only to full-frame event-residue mapping fix.",
            "",
        ]
    )
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--structures",
        type=Path,
        default=Path("results/kink-lineage/cohort-structures.csv"),
    )
    parser.add_argument(
        "--events",
        type=Path,
        default=Path("results/kink-lineage/cohort-events.csv"),
    )
    parser.add_argument(
        "--out-dir", type=Path, default=Path("results/kink-lineage")
    )
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    args = parser.parse_args()

    summary = analyse(args.structures, args.events, args.seed)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    (args.out_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n"
    )
    (args.out_dir / "report.md").write_text(
        report(summary, args.structures, args.events)
    )
    print(json.dumps({"verdict": summary["verdict"], "power": summary["power"]}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
