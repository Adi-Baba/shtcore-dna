#!/usr/bin/env python3
import csv
import hashlib
import tempfile
import unittest
from pathlib import Path

import trajectory_manifest


class TrajectoryManifestTests(unittest.TestCase):
    def write_manifest(self, root, **overrides):
        coordinate = root / "trajectory.cif"
        coordinate.write_text("data_test\n")
        sequence = "ACGT" * 2
        row = {
            "trajectory_id": "traj-1",
            "coordinate_file": coordinate.name,
            "atom_name": "C4'",
            "sequence": sequence,
            "sequence_sha256": hashlib.sha256(sequence.encode()).hexdigest(),
            "linking_number": "-2.0",
            "superhelical_density": "",
            "force_pN": "1.5",
            "condition_id": "seq1-lk1-force1",
            "source": "fixture",
        }
        row.update(overrides)
        path = root / "manifest.csv"
        with path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=trajectory_manifest.REQUIRED_COLUMNS)
            writer.writeheader()
            writer.writerow(row)
        return path

    def test_valid_manifest_resolves_relative_coordinate(self):
        with tempfile.TemporaryDirectory() as directory:
            rows = trajectory_manifest.read_manifest(self.write_manifest(Path(directory)))
            self.assertEqual(rows[0]["atom_name"], "C4'")
            self.assertTrue(Path(rows[0]["coordinate_file"]).is_absolute())

    def test_wrong_atom_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaisesRegex(ValueError, "atom_name"):
                trajectory_manifest.read_manifest(
                    self.write_manifest(Path(directory), atom_name="P")
                )

    def test_sequence_hash_is_rejected_when_stale(self):
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaisesRegex(ValueError, "sequence_sha256"):
                trajectory_manifest.read_manifest(
                    self.write_manifest(Path(directory), sequence_sha256="0" * 64)
                )

    def test_empty_sequence_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaisesRegex(ValueError, "empty sequence"):
                trajectory_manifest.read_manifest(
                    self.write_manifest(
                        Path(directory),
                        sequence="",
                        sequence_sha256=hashlib.sha256(b"").hexdigest(),
                    )
                )

    def test_linking_condition_is_required(self):
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaisesRegex(ValueError, "linking_number or superhelical_density"):
                trajectory_manifest.read_manifest(
                    self.write_manifest(Path(directory), linking_number="", superhelical_density="")
                )

    def test_missing_coordinate_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaisesRegex(ValueError, "coordinate_file"):
                trajectory_manifest.read_manifest(
                    self.write_manifest(Path(directory), coordinate_file="missing.cif")
                )


if __name__ == "__main__":
    unittest.main()
