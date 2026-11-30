#!/usr/bin/env python3
"""Tests for 15_extra_cohorts_analysis.py and 18_render_revision_values.py (synthetic data)."""

import csv
import json
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS / "lib"))
import stages  # noqa: E402
sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_confirmatory_analysis import synthetic  # noqa: E402


EXTRA = stages.load("15_extra_cohorts_analysis.py")
RENDER = stages.load("18_render_revision_values.py")


def write_evaluation(root, matches):
    """Two OOPS rows at 100% signal: one strong TOMTOM match, one too short; plus one 50% row."""
    root.mkdir(parents=True)
    fields = ["evaluation_id", "model", "signal_percent", "order_repeat", "meme_repeat", "input_repeat", "ap", "auroc"]
    rows = [("e1", "oops", "100", "0.5", "0.7"), ("e2", "oops", "100", "0.3", "0.6"), ("e3", "oops", "50", "0.1", "0.5")]
    with (root / "metrics.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t")
        writer.writeheader()
        for eid, model, level, ap, auroc in rows:
            writer.writerow({"evaluation_id": eid, "model": model, "signal_percent": level, "order_repeat": 0,
                             "meme_repeat": 0, "input_repeat": 0, "ap": ap, "auroc": auroc})
            (root / eid).mkdir()
            (root / eid / "result.json").write_text(json.dumps({"tomtom": matches.get(eid, [])}))


class ExtraCohortTests(unittest.TestCase):
    def test_reference_matches_require_p_value_and_overlap(self):
        with tempfile.TemporaryDirectory() as tmp:
            evaluation = Path(tmp) / "evaluation"
            write_evaluation(evaluation, {"e1": [{"p-value": "0.001", "Overlap": "10"}],
                                          "e2": [{"p-value": "0.001", "Overlap": "5"}],
                                          "e3": [{"p-value": "0.5", "Overlap": "10"}]})
            out = EXTRA.descriptive(evaluation, minimum_overlap=8)
            self.assertEqual(out["oops"]["100"]["n"], 2)
            self.assertEqual(out["oops"]["100"]["reference_matches"], 1)
            self.assertAlmostEqual(out["oops"]["100"]["mean_ap"], 0.4)
            self.assertEqual(out["oops"]["50"]["reference_matches"], 0)

    def test_fine_grid_absent_is_none(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.assertIsNone(EXTRA.fine_grid(Path(tmp), {"cohort": "x", "minimum_overlap": 8}, 10, 1))

    def test_statistics_report_interval_and_out_of_sample(self):
        out = EXTRA.statistics(synthetic(effect=0.6), boot=50, seed=1)
        for model in ("oops", "zoops"):
            self.assertEqual(len(out[model]["partial_ci95"]), 2)
            self.assertIn("delta_r2", out[model]["loto_out_of_sample"])
            self.assertNotIn("folds", out[model]["loto_out_of_sample"])


class RenderTests(unittest.TestCase):
    def test_number_formats_follow_the_published_style(self):
        self.assertEqual(RENDER.r3(0.2838), ".284")
        self.assertEqual(RENDER.r3(-0.1193), "-.119")
        self.assertEqual(RENDER.r3(1.0), "1.000")
        self.assertEqual(RENDER.pp(0.014489), "1.45")

    def test_macro_names_are_letters_only_and_unique(self):
        m = RENDER.Macros()
        m.add("RevFineOopsLotoDeltaRtwoPp", "0.69")
        with self.assertRaises(ValueError):
            m.add("RevFineOopsLotoDeltaRtwoPp", "1")
        with self.assertRaises(ValueError):
            m.add("Rev2Bad", "1")
        self.assertIn("\\newcommand{\\RevFineOopsLotoDeltaRtwoPp}{0.69}", m.text(["x"]))


if __name__ == "__main__":
    unittest.main()
