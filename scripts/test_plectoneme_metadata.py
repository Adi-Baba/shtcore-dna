#!/usr/bin/env python3
import csv
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


class ConstructMetadataTests(unittest.TestCase):
    def test_metadata_is_explicit_and_joins_extracted_sequences(self):
        with (ROOT / "results/external-plectoneme-construct-metadata.csv").open(newline="") as handle:
            rows = list(csv.DictReader(handle))
        required = {
            "construct_id",
            "sequence_available",
            "replicate_count",
            "control_class",
            "source_figure",
            "measurement_type",
            "density_status",
            "notes",
        }
        self.assertTrue(required.issubset(rows[0]))
        self.assertEqual(len(rows), len({row["construct_id"] for row in rows}))
        self.assertTrue(all(int(row["replicate_count"]) > 0 for row in rows))
        self.assertTrue(all(row["density_status"] == "missing_numeric_table" for row in rows))

        with (ROOT / "results/external-plectoneme-constructs.csv").open(newline="") as handle:
            sequence_ids = {row["construct_id"] for row in csv.DictReader(handle)}
        metadata_sequence_ids = {
            row["construct_id"] for row in rows if row["sequence_available"] == "true"
        }
        self.assertEqual(sequence_ids, metadata_sequence_ids)


if __name__ == "__main__":
    unittest.main()
