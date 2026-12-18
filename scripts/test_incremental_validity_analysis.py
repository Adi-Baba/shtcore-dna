#!/usr/bin/env python3
"""Fixtures for the frozen incremental-validity analysis contract."""

import math
import unittest

import incremental_validity_analysis as analysis


def ids_for_split(split: str, count: int, prefix: str = "E") -> list[str]:
    out = []
    index = 0
    while len(out) < count:
        candidate = f"{prefix}{index:05d}"
        if analysis.validation_split(candidate) == split:
            out.append(candidate)
        index += 1
    return out


def row(
    entry_id: str,
    protein: bool,
    length: int = 15,
    mean_curvature: float = 0.1,
    prominence: float = 3.0,
    curvature_sd: float = 0.01,
    torsion: float = 0.1,
    coherence: float = 0.5,
) -> dict:
    return {
        "entry_id": entry_id,
        "status": "ok",
        "skip_reason": "",
        "protein_complexed": str(protein).lower(),
        "paired_residues": str(length),
        "mean_curvature": str(mean_curvature),
        "max_curvature": str(mean_curvature * prominence),
        "median_curvature": str(mean_curvature),
        "curvature_sd": str(curvature_sd),
        "prominence": str(prominence),
        "torsion_abs_mean": str(torsion),
        "bend_direction_coherence": str(coherence),
    }


class AnalysisContractTests(unittest.TestCase):
    def test_split_is_deterministic_and_uses_both_classes(self):
        self.assertEqual(
            analysis.validation_split("1AOI"), analysis.validation_split("1aoi")
        )
        sample = {analysis.validation_split(f"E{i:04d}") for i in range(64)}
        self.assertEqual(sample, {"validation", "discovery"})

    def test_window_is_inclusive_and_excludes_outside(self):
        self.assertTrue(analysis.in_window({"paired_residues": "10"}))
        self.assertTrue(analysis.in_window({"paired_residues": "25"}))
        self.assertFalse(analysis.in_window({"paired_residues": "9"}))
        self.assertFalse(analysis.in_window({"paired_residues": "26"}))
        self.assertFalse(analysis.in_window({"paired_residues": "nan"}))

    def test_log1p_prominence_is_frozen(self):
        features = analysis.feature_row(row("A", True, prominence=3.0))
        self.assertAlmostEqual(features["log1p_prominence"], math.log(4.0))
        self.assertAlmostEqual(features["log_length"], math.log(15))

    def test_auc_handles_perfect_reversal_and_ties(self):
        self.assertEqual(analysis.auc([1, 1, 0, 0], [0.9, 0.8, 0.2, 0.1]), 1.0)
        self.assertEqual(analysis.auc([1, 1, 0, 0], [0.1, 0.2, 0.8, 0.9]), 0.0)
        self.assertAlmostEqual(analysis.auc([1, 0, 1, 0], [0.5, 0.5, 0.5, 0.5]), 0.5)
        self.assertTrue(math.isnan(analysis.auc([1, 1], [0.1, 0.2])))

    def test_logistic_recovers_a_separable_direction(self):
        rows = [[1.0, value] for value in (-2.0, -1.0, -0.5, 0.5, 1.0, 2.0)]
        labels = [0, 0, 0, 1, 1, 1]
        weights = analysis.fit_logistic(rows, labels, analysis.LAMBDA)
        self.assertGreater(weights[1], 0.0)
        scores = analysis.predict(rows, weights)
        self.assertEqual(analysis.auc(labels, scores), 1.0)

    def test_verdict_requires_all_three_conditions(self):
        self.assertEqual(analysis.verdict(0.10, 0.02, 0.01, True), "PASS")
        self.assertEqual(analysis.verdict(0.02, 0.02, 0.01, True), "FAIL")
        self.assertEqual(analysis.verdict(0.10, -0.01, 0.01, True), "FAIL")
        self.assertEqual(analysis.verdict(0.10, 0.02, 0.20, True), "FAIL")
        self.assertEqual(analysis.verdict(0.10, 0.02, 0.01, False), "NO POWER")

    def test_power_gate_is_explicit(self):
        validation = ids_for_split("validation", 4)
        rows = [row(entry_id, True) for entry_id in validation]
        summary = analysis.analyze(
            rows, seed=7, bootstrap_reps=20, permutation_reps=20
        )
        self.assertEqual(summary["verdict"], "NO POWER")
        self.assertFalse(summary["power_gate"]["powered"])

    def test_candidate_signal_is_detected_end_to_end(self):
        old_complexed = analysis.MIN_VALIDATION_COMPLEXED
        old_free = analysis.MIN_VALIDATION_FREE
        analysis.MIN_VALIDATION_COMPLEXED = 5
        analysis.MIN_VALIDATION_FREE = 5
        try:
            discovery = ids_for_split("discovery", 40)
            validation = ids_for_split("validation", 20)
            rows = []
            for index, entry_id in enumerate(discovery):
                protein = index % 2 == 0
                rows.append(
                    row(
                        entry_id,
                        protein,
                        torsion=1.0 if protein else 0.0,
                    )
                )
            for index, entry_id in enumerate(validation):
                protein = index % 2 == 0
                rows.append(
                    row(
                        entry_id,
                        protein,
                        torsion=1.0 if protein else 0.0,
                    )
                )
            summary = analysis.analyze(
                rows, seed=7, bootstrap_reps=200, permutation_reps=50
            )
            self.assertTrue(summary["power_gate"]["powered"])
            self.assertGreater(summary["primary"]["delta_auc"], 0.4)
            self.assertGreater(summary["primary"]["ci_low"], 0.0)
            self.assertLessEqual(summary["primary"]["permutation_p"], 0.05)
            self.assertEqual(summary["verdict"], "PASS")
        finally:
            analysis.MIN_VALIDATION_COMPLEXED = old_complexed
            analysis.MIN_VALIDATION_FREE = old_free

    def test_no_signal_fails(self):
        old_complexed = analysis.MIN_VALIDATION_COMPLEXED
        old_free = analysis.MIN_VALIDATION_FREE
        analysis.MIN_VALIDATION_COMPLEXED = 5
        analysis.MIN_VALIDATION_FREE = 5
        try:
            discovery = ids_for_split("discovery", 40)
            validation = ids_for_split("validation", 20)
            rows = []
            for index, entry_id in enumerate(discovery + validation):
                # Label alternates independently of every feature.
                rows.append(row(entry_id, index % 2 == 0))
            summary = analysis.analyze(
                rows, seed=7, bootstrap_reps=200, permutation_reps=50
            )
            self.assertEqual(summary["verdict"], "FAIL")
        finally:
            analysis.MIN_VALIDATION_COMPLEXED = old_complexed
            analysis.MIN_VALIDATION_FREE = old_free


if __name__ == "__main__":
    unittest.main()
