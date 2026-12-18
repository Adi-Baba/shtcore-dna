#!/usr/bin/env python3
import csv
import tempfile
import unittest
from pathlib import Path

import contour_score


class ContourScoreTests(unittest.TestCase):
    def test_repeated_contour_intervals_are_not_collapsed(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            mapping_path = root / "mapping.csv"
            section_path = root / "sections.csv"
            with mapping_path.open("w", newline="") as handle:
                writer = csv.writer(handle)
                writer.writerow(["entry_id", "strand_index", "residue_index", "construct_id", "base_position_bp"])
                for strand in (0, 1):
                    for residue in range(5):
                        writer.writerow(["E", strand, residue, "C", residue * 100])
            with section_path.open("w", newline="") as handle:
                writer = csv.writer(handle)
                writer.writerow(["entry_id", "axis_choice", "slice_index", "k", "contour_intervals"])
                writer.writerow(["E", "Pca", 4, 4, "s0:1-2@0.2;s1:1-2@0.8"])
            mapping = contour_score.read_mapping(mapping_path)
            scores, audit = contour_score.score_sections([section_path], mapping, 250)
            self.assertEqual(len(scores[("C", 0, 250)]), 2)
            self.assertEqual(scores[("C", 0, 250)], [2.0, 2.0])
            self.assertEqual(audit[0]["ambiguous_interval_count"], 1)
            self.assertEqual(audit[0]["contour_intervals"], "s0:1-2@0.2;s1:1-2@0.8")
            self.assertIn("C:s0:100-200@0.2", audit[0]["mapped_intervals"])

    def test_missing_endpoint_mapping_fails_closed(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            mapping_path = root / "mapping.csv"
            section_path = root / "sections.csv"
            mapping_path.write_text("entry_id,strand_index,residue_index,construct_id,base_position_bp\nE,0,1,C,100\n")
            section_path.write_text("entry_id,axis_choice,slice_index,k,contour_intervals\nE,Pca,0,3,s0:1-2@0.5\n")
            with self.assertRaises(ValueError):
                contour_score.score_sections([section_path], contour_score.read_mapping(mapping_path), 250)

    def test_one_entry_cannot_map_to_multiple_constructs(self):
        with tempfile.TemporaryDirectory() as directory:
            mapping_path = Path(directory) / "mapping.csv"
            mapping_path.write_text(
                "entry_id,strand_index,residue_index,construct_id,base_position_bp\n"
                "E,0,0,C0,0\nE,0,1,C1,100\n"
            )
            with self.assertRaisesRegex(ValueError, "multiple constructs"):
                contour_score.read_mapping(mapping_path)

    def test_interval_crossing_bins_keeps_both_ambiguous_bins(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            mapping_path = root / "mapping.csv"
            section_path = root / "sections.csv"
            mapping_path.write_text(
                "entry_id,strand_index,residue_index,construct_id,base_position_bp\n"
                "E,0,0,C,200\nE,0,1,C,300\n"
            )
            section_path.write_text(
                "entry_id,axis_choice,slice_index,k,contour_intervals\n"
                "E,Pca,0,4,s0:0-1@0.5\n"
            )
            scores, audit = contour_score.score_sections(
                [section_path], contour_score.read_mapping(mapping_path), 250
            )
            self.assertEqual(sorted(scores), [("C", 0, 250), ("C", 250, 500)])
            self.assertEqual(audit[0]["interval_count"], 1)
            self.assertEqual(audit[0]["touched_bin_count"], 2)

    def test_multipass_without_mapping_and_invalid_fraction_fail_closed(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            mapping_path = root / "mapping.csv"
            section_path = root / "sections.csv"
            mapping_path.write_text(
                "entry_id,strand_index,residue_index,construct_id,base_position_bp\n"
                "E,0,1,C,100\nE,0,2,C,200\n"
            )
            section_path.write_text(
                "entry_id,axis_choice,slice_index,k,contour_intervals\n"
                "E,Pca,0,3,\n"
            )
            with self.assertRaises(ValueError):
                contour_score.score_sections([section_path], contour_score.read_mapping(mapping_path), 250)
            section_path.write_text(
                "entry_id,axis_choice,slice_index,k,contour_intervals\n"
                "E,Pca,0,3,s0:1-2@1.2\n"
            )
            with self.assertRaises(ValueError):
                contour_score.score_sections([section_path], contour_score.read_mapping(mapping_path), 250)


if __name__ == "__main__":
    unittest.main()

