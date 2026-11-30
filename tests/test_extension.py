#!/usr/bin/env python3
"""Tests for 19_select_fine_windows.py and the STREME parser (synthetic data)."""
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS / "lib"))
import stages  # noqa: E402


WINDOWS = stages.load("19_select_fine_windows.py")
STREME = stages.load("20_streme_benchmark.py")


def description(ap, hits=10):
    return {m: {f"{k:g}": {"n": 10, "mean_ap": v, "reference_matches": hits if k == 100 else 0} for k, v in ap.items()}
            for m in ("oops", "zoops")}


class WindowTests(unittest.TestCase):
    def test_largest_drop_gives_four_interior_levels(self):
        w = WINDOWS.select_window({100.: .7, 75.: .65, 50.: .2, 25.: .1, 10.: .1, 0.: .1})
        self.assertEqual((w["upper"], w["lower"], w["levels"]), (75., 50., [70., 65., 60., 55.]))

    def test_tie_goes_to_higher_pair(self):
        w = WINDOWS.select_window({100.: .9, 75.: .6, 50.: .3, 25.: .3, 10.: .3, 0.: .3})
        self.assertEqual(w["levels"], [95., 90., 85., 80.])

    def test_eligibility_needs_ten_of_ten_in_both_models(self):
        ap = {100.: .7, 75.: .6, 50.: .2, 25.: .1, 10.: .1, 0.: .1}
        self.assertTrue(WINDOWS.decide(description(ap))["eligible"])
        self.assertFalse(WINDOWS.decide(description(ap, hits=9))["eligible"])


class StremeParserTests(unittest.TestCase):
    def test_reads_first_motif_and_checks_width(self):
        text = "MOTIF 1-AC STREME-1\nletter-probability matrix: alength= 4 w= 2 nsites= 12 S= 1E-5 E= 1\n" \
               " 0.5 0.5 0 0\n 0 0 0.25 0.75\n"
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "streme.txt"
            path.write_text(text)
            matrix, sites = STREME.parse_streme_text(path)
            self.assertEqual(sites, 12.)
            self.assertEqual(len(matrix), 2)
            self.assertEqual(matrix[1], (0., 0., .25, .75))
            path.write_text(path.read_text().replace("w= 2", "w= 3"))
            with self.assertRaises(ValueError):
                STREME.parse_streme_text(path)

    def test_no_motif_is_reported_not_invented(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "streme.txt"
            path.write_text("MEME version 5\n")
            self.assertEqual(STREME.parse_streme_text(path), (None, None))


if __name__ == "__main__":
    unittest.main()
