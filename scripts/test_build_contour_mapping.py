#!/usr/bin/env python3
import csv
import tempfile
import unittest
from pathlib import Path

import build_contour_mapping


class ContourMappingTests(unittest.TestCase):
    def test_sorted_chain_indices_and_explicit_positions(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "assignments.csv"
            path.write_text(
                "entry,chain,residue_index,base_position_bp\n"
                "E,Z,1,101\nE,A,0,200\nE,Z,0,100\nE,A,1,201\n"
            )
            rows = build_contour_mapping.read_assignments(path, "entry")
            self.assertEqual(rows, [("E", 0, 0, "E", 200), ("E", 0, 1, "E", 201), ("E", 1, 0, "E", 100), ("E", 1, 1, "E", 101)])

    def test_three_chains_fail_closed(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "assignments.csv"
            path.write_text(
                "entry,chain,residue_index\nE,A,0\nE,B,0\nE,C,0\n"
            )
            with self.assertRaises(ValueError):
                build_contour_mapping.read_assignments(path, "entry")


if __name__ == "__main__":
    unittest.main()
