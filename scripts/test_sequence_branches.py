import csv
import unittest
from collections import defaultdict
from pathlib import Path


class SequenceBranchExportTests(unittest.TestCase):
    def test_wrapped_nucleosomes_keep_multiple_energy_branches(self):
        path = (
            Path(__file__).resolve().parents[1]
            / "results"
            / "sequence-branch-audit"
            / "sequence-sht-slice-branches.csv"
        )
        with path.open(newline="") as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(
            {
                "entry",
                "chain",
                "level",
                "slice_index",
                "slice_height_angstrom",
                "branch_index",
                "sequence_start",
                "sequence_end",
                "free_energy_density_kcal_mol_per_angstrom",
                "free_energy_sd_density_kcal_mol_per_angstrom",
                "status",
                "candidate_count",
                "sht_source_start",
                "sht_source_end",
            },
            set(rows[0]),
        )
        grouped = defaultdict(list)
        for row in rows:
            grouped[(row["entry"], row["chain"], row["level"], row["slice_index"])].append(row)
        for entry in ("3O62", "1KX4", "1KX5"):
            candidates = [
                row
                for key, values in grouped.items()
                if key[0] == entry
                for row in values
                if int(row["candidate_count"] or 0) > 1
            ]
            self.assertGreater(len(candidates), 0)
            self.assertTrue(all(row["status"] in {"Exact", "Interpolated"} for row in candidates))
            self.assertTrue(all(row["sht_source_start"] and row["sht_source_end"] for row in candidates))


if __name__ == "__main__":
    unittest.main()
