#!/usr/bin/env python3
"""Fixtures for the frozen kink–lineage analysis contract."""

import csv
import math
import tempfile
import unittest
from pathlib import Path

import kink_lineage_analysis as analysis


STRUCTURE_FIELDS = [
    "entry_id",
    "status",
    "skip_reason",
    "protein_complexed",
    "chains",
    "paired_residues",
    "valid_slices",
    "interior_start",
    "interior_end",
    "interior_residues",
    "kink_points",
    "mean_curvature",
    "max_curvature",
    "median_curvature",
    "prominence",
    "kink_present",
    "kink_residue",
    "merge_split_events",
    "near_kink_events",
    "axis_x",
    "axis_y",
    "axis_z",
]

EVENT_FIELDS = [
    "entry_id",
    "protein_complexed",
    "node_id",
    "event_kind",
    "slice_index",
    "height_angstrom",
    "event_residue",
    "kink_residue",
    "distance_residues",
    "near_kink",
]


def ids_for_split(split: str, count: int, prefix: str = "E") -> list[str]:
    out = []
    index = 0
    while len(out) < count:
        candidate = f"{prefix}{index:05d}"
        if analysis.validation_split(candidate) == split:
            out.append(candidate)
        index += 1
    return out


def structure(entry_id: str, protein: bool, present: bool = True) -> dict:
    return {
        "entry_id": entry_id,
        "status": "ok",
        "skip_reason": "",
        "protein_complexed": str(protein).lower(),
        "chains": "A:B",
        "paired_residues": 40,
        "valid_slices": 100,
        "interior_start": 9,
        "interior_end": 90,
        "interior_residues": 100,
        "kink_points": 40,
        "mean_curvature": 0.2,
        "max_curvature": 1.2,
        "median_curvature": 0.2,
        "prominence": 3.0,
        "kink_present": str(present).lower(),
        "kink_residue": 20,
        "merge_split_events": 1,
        "near_kink_events": 1,
        "axis_x": 0.0,
        "axis_y": 0.0,
        "axis_z": 1.0,
    }


def event(entry_id: str, protein: bool, near: bool, index: int = 0) -> dict:
    return {
        "entry_id": entry_id,
        "protein_complexed": str(protein).lower(),
        "node_id": str(index),
        "event_kind": "split",
        "slice_index": "50",
        "height_angstrom": "10.0",
        "event_residue": "20" if near else "80",
        "kink_residue": "20",
        "distance_residues": "0" if near else "60",
        "near_kink": str(near).lower(),
    }


class AnalysisContractTests(unittest.TestCase):
    def run_analysis(self, structures, events):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            structures_path = root / "structures.csv"
            events_path = root / "events.csv"
            with structures_path.open("w", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=STRUCTURE_FIELDS)
                writer.writeheader()
                writer.writerows(structures)
            with events_path.open("w", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=EVENT_FIELDS)
                writer.writeheader()
                writer.writerows(events)
            return analysis.analyse(structures_path, events_path, 20261204)

    def test_split_is_deterministic_and_uses_both_classes(self):
        first = analysis.validation_split("1AOI")
        self.assertEqual(first, analysis.validation_split("1aoi"))
        sample = {analysis.validation_split(f"E{i:04d}") for i in range(64)}
        self.assertEqual(sample, {"validation", "discovery"})

    def test_null_probability_is_capped(self):
        self.assertEqual(analysis.null_probability(0), 1.0)
        self.assertEqual(analysis.null_probability(2), 1.0)
        self.assertAlmostEqual(analysis.null_probability(10), 0.7)
        self.assertAlmostEqual(analysis.null_probability(100), 0.07)

    def test_effect_matches_observed_minus_expected(self):
        structures = {"A": {"interior_residues": "10"}, "B": {"interior_residues": "100"}}
        events = [
            {"entry_id": "A", "near_kink": "true", "event_kind": "merge"},
            {"entry_id": "B", "near_kink": "false", "event_kind": "split"},
        ]
        aggregates = analysis.cluster_aggregates(structures, events, {"A", "B"})
        summary = analysis.summarize_aggregates(aggregates)
        self.assertEqual(summary["events"], 2)
        self.assertEqual(summary["near"], 1)
        self.assertAlmostEqual(summary["observed"], 0.5)
        self.assertAlmostEqual(summary["null"], (0.7 + 0.07) / 2)
        self.assertAlmostEqual(summary["effect"], 0.5 - 0.385)

    def test_bootstrap_is_seeded(self):
        aggregates = [(2, 1, 0.4), (3, 1, 0.3), (1, 1, 0.1)]
        left = analysis.cluster_bootstrap(
            aggregates, analysis.random.Random(7), reps=50
        )
        right = analysis.cluster_bootstrap(
            aggregates, analysis.random.Random(7), reps=50
        )
        self.assertEqual(left, right)

    def test_no_power_verdict_is_explicit(self):
        validation = ids_for_split("validation", 3)
        structures = [structure(entry_id, True) for entry_id in validation]
        events = [event(entry_id, True, True) for entry_id in validation]
        summary = self.run_analysis(structures, events)
        self.assertEqual(summary["verdict"], "NO POWER")
        self.assertFalse(summary["power"]["passes"])

    def test_primary_fails_without_effect(self):
        validation = ids_for_split("validation", 45)
        structures = [structure(entry_id, True) for entry_id in validation]
        events = [event(entry_id, True, False) for entry_id in validation]
        summary = self.run_analysis(structures, events)
        self.assertTrue(summary["power"]["passes"])
        self.assertEqual(summary["verdict"], "FAIL")
        self.assertLess(summary["primary_validation_protein"]["effect"], 0.0)

    def test_primary_passes_but_dna_control_can_falsify(self):
        validation = ids_for_split("validation", 45)
        dna_only = ids_for_split("validation", 25, prefix="D")
        structures = [structure(entry_id, True) for entry_id in validation]
        structures += [structure(entry_id, False) for entry_id in dna_only]
        events = [event(entry_id, True, True) for entry_id in validation]
        events += [event(entry_id, False, True) for entry_id in dna_only]
        summary = self.run_analysis(structures, events)
        self.assertEqual(summary["verdict"], "FAIL (protein-specific control)")
        self.assertEqual(summary["protein_specific"], "falsified")

    def test_primary_passes_with_underpowered_dna_control(self):
        validation = ids_for_split("validation", 45)
        structures = [structure(entry_id, True) for entry_id in validation]
        events = [event(entry_id, True, True) for entry_id in validation]
        summary = self.run_analysis(structures, events)
        self.assertEqual(summary["verdict"], "PASS")
        self.assertEqual(
            summary["protein_specific"], "underpowered_dna_control"
        )
        self.assertTrue(math.isfinite(summary["primary_validation_protein"]["ci_low"]))
        self.assertGreater(summary["primary_validation_protein"]["ci_low"], 0.0)


if __name__ == "__main__":
    unittest.main()
