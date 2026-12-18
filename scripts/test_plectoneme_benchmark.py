#!/usr/bin/env python3
"""Small standard-library tests for the external benchmark contract."""

import csv
import sys
import tempfile
import unittest
from pathlib import Path

import plectoneme_benchmark as benchmark


def fixture_sequence(index):
    sequence = list("ACGT" * 125)
    position = index % len(sequence)
    sequence[position] = "C" if sequence[position] != "C" else "G"
    return "".join(sequence)


class BenchmarkContractTests(unittest.TestCase):
    def test_250_bp_validation_and_metrics_are_deterministic(self):
        constructs = [f"c{i}" for i in range(10)]
        labels = []
        baseline = {}
        sht = {}
        for construct_index, construct in enumerate(constructs):
            for start in (0, 250):
                key = (construct, start, start + 250)
                density = float(construct_index + (start > 0))
                labels.append(
                    {
                        "construct_id": construct,
                        "sequence": fixture_sequence(construct_index),
                        "bin_start_bp": start,
                        "bin_end_bp": start + 250,
                        "plectoneme_density": density,
                        "measurement_sd": None,
                        "replicate_count": 3,
                        "control_class": "relaxed_control" if construct == "c0" else "construct",
                        "source": "fixture",
                        "source_figure": "fixture",
                    }
                )
                baseline[key] = density
                sht[key] = density + (0.1 if start == 250 else 0.0)
        audit = benchmark.validate_join(labels, baseline, sht)
        self.assertEqual(len(audit), 20)
        gates = {
            construct: {
                "construct_id": construct,
                "refinement_ok": True,
                "mirror_ok": True,
                "axis_stability_ok": True,
                "trajectory_adapter_ok": True,
                "trajectory_source": "fixture",
                "gate_pass": True,
            }
            for construct in constructs
        }
        first = benchmark.evaluate(labels, baseline, sht, gates, 20_261_118, 200)
        second = benchmark.evaluate(labels, baseline, sht, gates, 20_261_118, 200)
        self.assertEqual(first, second)
        summary = first[0][-1]
        for metric in (
            "baseline_spearman",
            "sht_spearman",
            "sht_minus_baseline",
            "baseline_localization_error_bp",
            "sht_localization_error_bp",
            "sht_minus_baseline_localization_error_bp",
            "baseline_event_enrichment",
            "sht_event_enrichment",
            "sht_minus_baseline_event_enrichment",
        ):
            self.assertIn(f"{metric}_ci_low", summary)
            self.assertIn(f"{metric}_ci_high", summary)
            self.assertLessEqual(summary[f"{metric}_ci_low"], summary[f"{metric}_ci_high"])

    def test_gate_failure_is_not_silently_dropped(self):
        labels = [
            {
                "construct_id": f"c{i}",
                "sequence": "ACGT" * 125,
                "bin_start_bp": 0,
                "bin_end_bp": 250,
                "plectoneme_density": float(i),
                "measurement_sd": None,
                "replicate_count": 2,
                "control_class": "relaxed_control",
                "source": "fixture",
                "source_figure": "fixture",
            }
            for i in range(2)
        ]
        baseline = {(row["construct_id"], 0, 250): row["plectoneme_density"] for row in labels}
        sht = dict(baseline)
        gates = {
            "c0": {"refinement_ok": False, "mirror_ok": True, "axis_stability_ok": True, "trajectory_adapter_ok": True, "trajectory_source": "fixture", "gate_pass": False},
            "c1": {"refinement_ok": True, "mirror_ok": True, "axis_stability_ok": True, "trajectory_adapter_ok": True, "trajectory_source": "fixture", "gate_pass": True},
        }
        metrics, verdict = benchmark.evaluate(labels, baseline, sht, gates, 1, 200)
        self.assertEqual(metrics, [])
        self.assertEqual(verdict, "tube_model_limitation_gate_failure")

    def test_missing_relaxed_control_is_inconclusive(self):
        labels = [
            {
                "construct_id": f"c{i}",
                "sequence": fixture_sequence(i),
                "bin_start_bp": 0,
                "bin_end_bp": 250,
                "plectoneme_density": float(i + 1),
                "measurement_sd": None,
                "replicate_count": 2,
                "control_class": "construct",
                "source": "fixture",
                "source_figure": "fixture",
            }
            for i in range(10)
        ]
        baseline = {(row["construct_id"], 0, 250): 1.0 for row in labels}
        sht = dict(baseline)
        gates = {
            row["construct_id"]: {
                "refinement_ok": True,
                "mirror_ok": True,
                "axis_stability_ok": True,
                "trajectory_adapter_ok": True,
                "trajectory_source": "fixture",
                "gate_pass": True,
            }
            for row in labels
        }
        metrics, verdict = benchmark.evaluate(labels, baseline, sht, gates)
        self.assertEqual(metrics, [])
        self.assertEqual(verdict, "inconclusive_missing_relaxed_controls")

    def test_missing_trajectory_adapter_is_inconclusive(self):
        labels = [
            {
                "construct_id": f"c{i}",
                "sequence": fixture_sequence(i),
                "bin_start_bp": 0,
                "bin_end_bp": 250,
                "plectoneme_density": float(i + 1),
                "measurement_sd": None,
                "replicate_count": 2,
                "control_class": "relaxed_control" if i == 0 else "construct",
                "source": "fixture",
                "source_figure": "fixture",
            }
            for i in range(10)
        ]
        baseline = {(row["construct_id"], 0, 250): 1.0 for row in labels}
        sht = dict(baseline)
        gates = {
            row["construct_id"]: {
                "refinement_ok": True,
                "mirror_ok": True,
                "axis_stability_ok": True,
                "gate_pass": True,
            }
            for row in labels
        }
        metrics, verdict = benchmark.evaluate(labels, baseline, sht, gates)
        self.assertEqual(metrics, [])
        self.assertEqual(verdict, "inconclusive_missing_trajectory_adapter")

    def test_gate_csv_requires_explicit_boolean_columns(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "gates.csv"
            path.write_text(
                "construct_id,refinement_ok,mirror_ok,axis_stability_ok,axis_choice\n"
                "c0,true,yes,1,raw-theorem5\n"
            )
            gates = benchmark.read_gates(path)
            self.assertTrue(gates["c0"]["gate_pass"])
            self.assertEqual(gates["c0"]["axis_choice"], "raw-theorem5")

            path.write_text(
                "construct_id,refinement_ok,mirror_ok,axis_stability_ok,convention_sign_ok,straight_control_ok,mirror_error,straight_control_max_k,straight_control_multipass_fraction,straight_control_resolution_delta\n"
                "c0,true,true,true,false,false,0.01,3,0.03125,0.0\n"
            )
            parsed = benchmark.read_gates(path)["c0"]
            self.assertAlmostEqual(parsed["mirror_error"], 0.01)
            self.assertFalse(parsed["convention_sign_ok"])
            self.assertFalse(parsed["straight_control_ok"])
            self.assertEqual(parsed["straight_control_max_k"], 3.0)
            self.assertAlmostEqual(parsed["straight_control_multipass_fraction"], 0.03125)
            self.assertEqual(parsed["straight_control_resolution_delta"], 0.0)

            path.write_text(
                "construct_id,refinement_ok,mirror_ok,axis_stability_ok,trajectory_adapter_ok,trajectory_source\n"
                "c0,true,true,true,true,fixture\n"
            )
            parsed = benchmark.read_gates(path)["c0"]
            self.assertTrue(parsed["trajectory_adapter_ok"])
            self.assertEqual(parsed["trajectory_source"], "fixture")

            path.write_text(
                "construct_id,refinement_ok,mirror_ok,axis_stability_ok\n"
                "c0,maybe,true,true\n"
            )
            with self.assertRaises(ValueError):
                benchmark.read_gates(path)

    def test_failed_straight_control_is_tube_limitation(self):
        labels = []
        baseline = {}
        sht = {}
        for index in range(10):
            construct = f"c{index}"
            row = {
                "construct_id": construct,
                "sequence": fixture_sequence(index),
                "bin_start_bp": 0,
                "bin_end_bp": 250,
                "plectoneme_density": float(index + 1),
                "measurement_sd": None,
                "replicate_count": 2,
                "control_class": "relaxed_control" if index == 0 else "construct",
                "source": "fixture",
                "source_figure": "fixture",
            }
            labels.append(row)
            key = (construct, 0, 250)
            baseline[key] = 1.0
            sht[key] = 1.0
        gates = {
            row["construct_id"]: {
                "refinement_ok": True,
                "mirror_ok": True,
                "axis_stability_ok": True,
                "straight_control_ok": row["construct_id"] != "c0",
                "trajectory_adapter_ok": True,
                "trajectory_source": "fixture",
                "gate_pass": True,
            }
            for row in labels
        }
        metrics, verdict = benchmark.evaluate(labels, baseline, sht, gates)
        self.assertEqual(metrics, [])
        self.assertEqual(verdict, "tube_model_limitation_gate_failure")

    def test_incomplete_score_join_fails_closed(self):
        labels = [
            {
                "construct_id": "c0",
                "sequence": "ACGT" * 125,
                "bin_start_bp": 0,
                "bin_end_bp": 250,
                "plectoneme_density": 1.0,
                "measurement_sd": None,
                "replicate_count": 2,
                "control_class": "relaxed_control",
                "source": "fixture",
                "source_figure": "fixture",
            },
            {
                "construct_id": "c0",
                "sequence": "ACGT" * 125,
                "bin_start_bp": 250,
                "bin_end_bp": 500,
                "plectoneme_density": 2.0,
                "measurement_sd": None,
                "replicate_count": 2,
                "control_class": "relaxed_control",
                "source": "fixture",
                "source_figure": "fixture",
            },
        ]
        baseline = {("c0", 0, 250): 1.0}
        sht = {("c0", 0, 250): 1.0}
        gates = {"c0": {"gate_pass": True}}
        metrics, verdict = benchmark.evaluate(labels, baseline, sht, gates)
        self.assertEqual(metrics, [])
        self.assertEqual(verdict, "inconclusive_incomplete_score_join")

    def test_wrong_sign_is_predeclared_falsification(self):
        labels = [
            {
                "construct_id": f"c{i}",
                "sequence": "ACGT" * 125,
                "bin_start_bp": 0,
                "bin_end_bp": 250,
                "plectoneme_density": float(i),
                "measurement_sd": None,
                "replicate_count": 2,
                "control_class": "relaxed_control" if i == 0 else "construct",
                "source": "fixture",
                "source_figure": "fixture",
            }
            for i in range(3)
        ]
        baseline = {(row["construct_id"], 0, 250): 1.0 for row in labels}
        sht = dict(baseline)
        gates = {
            row["construct_id"]: {
                "refinement_ok": True,
                "mirror_ok": True,
                "axis_stability_ok": True,
                "convention_sign_ok": row["construct_id"] == "c0",
                "trajectory_adapter_ok": True,
                "trajectory_source": "fixture",
                "gate_pass": True,
            }
            for row in labels
        }
        metrics, verdict = benchmark.evaluate(labels, baseline, sht, gates)
        self.assertEqual(metrics, [])
        self.assertEqual(verdict, "falsified_geometric_convention")

    def test_bin_outside_sequence_fails_closed(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "labels.csv"
            path.write_text(
                "construct_id,sequence,bin_start_bp,bin_end_bp,plectoneme_density,"
                "measurement_sd,replicate_count,control_class,source,source_figure\n"
                "c0,ACGT,0,250,1,,2,control,fixture,fixture\n"
            )
            with self.assertRaises(ValueError):
                benchmark.read_labels(path)

    def test_score_bins_match_label_resolution(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "scores.csv"
            path.write_text(
                "construct_id,bin_start_bp,bin_end_bp,score\n"
                "c0,-1,249,1.0\n"
            )
            with self.assertRaises(ValueError):
                benchmark.read_scores(path)

    def test_negative_score_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "scores.csv"
            path.write_text(
                "construct_id,bin_start_bp,bin_end_bp,score\n"
                "c0,0,250,-0.1\n"
            )
            with self.assertRaisesRegex(ValueError, "score must be non-negative"):
                benchmark.read_scores(path)

    def test_construct_sequence_cannot_change_between_bins(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "labels.csv"
            path.write_text(
                "construct_id,sequence,bin_start_bp,bin_end_bp,plectoneme_density,"
                "measurement_sd,replicate_count,control_class,source,source_figure\n"
                f"c0,{fixture_sequence(0)},0,250,1,,2,control,fixture,fixture\n"
                f"c0,{fixture_sequence(1)},250,500,1,,2,control,fixture,fixture\n"
            )
            with self.assertRaises(ValueError):
                benchmark.read_labels(path)

    def test_invalid_input_replaces_stale_outputs(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            labels_path = root / "labels.csv"
            output_dir = root / "out"
            output_dir.mkdir()
            labels_path.write_text("not,the,required,schema\n")
            (output_dir / "benchmark-audit.csv").write_text("stale\n")
            (output_dir / "benchmark-metrics.csv").write_text("stale\n")
            original_argv = sys.argv
            try:
                sys.argv = [
                    "plectoneme_benchmark.py",
                    "--input",
                    str(labels_path),
                    "--output-dir",
                    str(output_dir),
                ]
                self.assertEqual(benchmark.main(), 2)
            finally:
                sys.argv = original_argv
            self.assertIn("invalid_input", (output_dir / "benchmark-audit.csv").read_text())
            self.assertIn("invalid_input", (output_dir / "benchmark-metrics.csv").read_text())

    def test_missing_source_is_explicit(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            args = type("Args", (), {"output_dir": root})()
            benchmark.write_unavailable(args)
            self.assertIn("blocked_raw_labels_unavailable", (root / "benchmark-status.md").read_text())
            self.assertIn("blocked_raw_labels_unavailable", (root / "benchmark-metrics.csv").read_text())

    def test_audit_schema_has_unique_gate_columns(self):
        row = {
            "construct_id": "c0",
            "sequence": "ACGT" * 125,
            "bin_start_bp": 0,
            "bin_end_bp": 250,
            "plectoneme_density": 1.0,
            "measurement_sd": None,
            "replicate_count": 2,
            "control_class": "construct",
            "source": "fixture",
            "source_figure": "fixture",
        }
        gates = {
            "c0": {
                "construct_id": "c0",
                "refinement_ok": True,
                "mirror_ok": True,
                "axis_stability_ok": True,
                "gate_pass": True,
                "axis_choice": "raw-theorem5",
            }
        }
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "audit.csv"
            benchmark.write_audit(path, benchmark.validate_join([row], {}, {}, gates))
            with path.open(newline="") as handle:
                header = next(csv.reader(handle))
            self.assertEqual(len(header), len(set(header)))

    def test_audit_marks_missing_trajectory_provenance_as_failed(self):
        row = {
            "construct_id": "c0",
            "sequence": "ACGT" * 125,
            "bin_start_bp": 0,
            "bin_end_bp": 250,
            "plectoneme_density": 1.0,
            "measurement_sd": None,
            "replicate_count": 2,
            "control_class": "construct",
            "source": "fixture",
            "source_figure": "fixture",
        }
        gates = {
            "c0": {
                "refinement_ok": True,
                "mirror_ok": True,
                "axis_stability_ok": True,
                "gate_pass": True,
            }
        }
        audit = benchmark.validate_join([row], {}, {}, gates)
        self.assertEqual(audit[0]["gate_status"], "failed")

    def test_cli_pipeline_accepts_complete_synthetic_fixture(self):
        """The fixture exercises the handoff contract, not biology."""
        constructs = [f"fixture-{index:02d}" for index in range(20)]
        label_fields = benchmark.LABEL_COLUMNS
        score_fields = benchmark.SCORE_COLUMNS
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            labels_path = root / "labels.csv"
            baseline_path = root / "baseline.csv"
            sht_path = root / "sht.csv"
            gates_path = root / "gates.csv"
            output_dir = root / "out"
            with labels_path.open("w", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=label_fields)
                writer.writeheader()
                for index, construct in enumerate(constructs):
                    for start in (0, 250):
                        writer.writerow(
                            {
                                "construct_id": construct,
                                "sequence": fixture_sequence(index),
                                "bin_start_bp": start,
                                "bin_end_bp": start + 250,
                                "plectoneme_density": float(index + (start > 0)),
                                "measurement_sd": "",
                                "replicate_count": 3,
                                "control_class": "relaxed_control" if index == 0 else "synthetic_fixture",
                                "source": "unit_test",
                                "source_figure": "none",
                            }
                        )
            with baseline_path.open("w", newline="") as handle, sht_path.open(
                "w", newline=""
            ) as sht_handle:
                baseline_writer = csv.DictWriter(handle, fieldnames=score_fields)
                sht_writer = csv.DictWriter(sht_handle, fieldnames=score_fields)
                baseline_writer.writeheader()
                sht_writer.writeheader()
                for index, construct in enumerate(constructs):
                    for start in (0, 250):
                        key = float(index + (start > 0))
                        baseline_writer.writerow(
                            {
                                "construct_id": construct,
                                "bin_start_bp": start,
                                "bin_end_bp": start + 250,
                                "score": key,
                            }
                        )
                        sht_writer.writerow(
                            {
                                "construct_id": construct,
                                "bin_start_bp": start,
                                "bin_end_bp": start + 250,
                                "score": key,
                            }
                        )
            with gates_path.open("w", newline="") as handle:
                writer = csv.DictWriter(
                    handle,
                    fieldnames=benchmark.GATE_COLUMNS
                    + ("trajectory_adapter_ok", "trajectory_source"),
                )
                writer.writeheader()
                for construct in constructs:
                    writer.writerow(
                        {
                            "construct_id": construct,
                            "refinement_ok": "true",
                            "mirror_ok": "true",
                            "axis_stability_ok": "true",
                            "trajectory_adapter_ok": "true",
                            "trajectory_source": "fixture",
                        }
                    )
            original_argv = sys.argv
            try:
                sys.argv = [
                    "plectoneme_benchmark.py",
                    "--input",
                    str(labels_path),
                    "--baseline",
                    str(baseline_path),
                    "--sht",
                    str(sht_path),
                    "--gates",
                    str(gates_path),
                    "--output-dir",
                    str(output_dir),
                    "--resamples",
                    "200",
                ]
                self.assertEqual(benchmark.main(), 0)
            finally:
                sys.argv = original_argv
            status = (output_dir / "benchmark-status.md").read_text()
            self.assertIn("inconclusive_no_incremental_value", status)
            with (output_dir / "benchmark-audit.csv").open(newline="") as handle:
                self.assertEqual(len(list(csv.DictReader(handle))), 40)
            self.assertTrue((output_dir / "benchmark-metrics.csv").exists())


if __name__ == "__main__":
    unittest.main()

