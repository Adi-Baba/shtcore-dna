import unittest
from pathlib import Path

from validate_ihf_controls import EXPECTED, check_entry


class IHFControlAuditTests(unittest.TestCase):
    def test_checked_in_static_panel_matches_raw_exports(self):
        root = Path(__file__).resolve().parents[1] / "results" / "ihf-sht-controls"
        for entry in EXPECTED:
            result = check_entry(root, entry)
            self.assertGreaterEqual(result["apex_rows"], 2)
            self.assertGreater(result["events"], 0)


if __name__ == "__main__":
    unittest.main()
