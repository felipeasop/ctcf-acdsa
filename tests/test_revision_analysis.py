#!/usr/bin/env python3
"""Tests for 14_revision_analysis.py."""

import math
import sys
import unittest
from pathlib import Path

import numpy as np

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS / "lib"))
import stages  # noqa: E402
sys.path.insert(0, str(Path(__file__).resolve().parent))
import revision_stats as RS  # noqa: E402
from test_confirmatory_analysis import synthetic  # noqa: E402


FINAL = stages.load("11_final_analysis.py")
REV = stages.load("14_revision_analysis.py")


class RevisionAnalysisTests(unittest.TestCase):
    def test_generic_partial_reproduces_the_published_estimator(self):
        rows = synthetic(effect=0.4, seed=11)
        for model in ("oops", "zoops"):
            published = FINAL.conditional_statistic(rows, model)
            generic = RS.centred_partial(rows, model, "jsd", RS.control_names(model))
            for key in ("partial_r", "baseline_r2", "full_r2", "delta_r2", "within_cell_r"):
                self.assertAlmostEqual(generic[key], published[key], places=12)

    def test_no_control_baseline_is_the_group_mean(self):
        rows = synthetic(effect=0.6, seed=5)
        result = RS.leave_one_cluster_out(rows, "oops", RS.trajectory_cluster, controls=[])
        self.assertAlmostEqual(result["baseline_r2"], 0.0, delta=0.15)
        self.assertGreater(result["full_r2"], result["baseline_r2"])

    def test_sign_test_and_fisher_interval(self):
        self.assertAlmostEqual(REV.sign_test_p(15, 30), 1.0)
        self.assertAlmostEqual(REV.sign_test_p(30, 30), 2 / 2 ** 30)
        self.assertAlmostEqual(REV.sign_test_p(0, 30), 2 / 2 ** 30)
        low, high = REV.fisher_interval(0.5, 30)
        self.assertLess(low, 0.5)
        self.assertGreater(high, 0.5)
        self.assertAlmostEqual(math.atanh(high) - math.atanh(0.5), math.atanh(0.5) - math.atanh(low))

    def test_trajectory_level_counts_trajectories_not_pairs(self):
        rows = synthetic(effect=0.7, seed=2)
        result = REV.trajectory_level(rows, "zoops")
        self.assertEqual(result["trajectories"], 20)
        self.assertEqual(result["pairs"], 80)
        self.assertGreater(result["within_trajectory_positive"], 10)

    def test_effect_size_matches_full_model_slope(self):
        rows = synthetic(effect=0.5, seed=8)
        effect = REV.effect_size(rows, "oops")
        self.assertAlmostEqual(effect["slope_loss_per_jsd"], 0.5, delta=0.15)
        self.assertAlmostEqual(effect["ap_loss_per_sd_jsd"],
                               effect["slope_loss_per_jsd"] * effect["within_group_sd_jsd"])
        self.assertTrue(np.isfinite(effect["residual_sd_loss_given_controls"]))


if __name__ == "__main__":
    unittest.main()
