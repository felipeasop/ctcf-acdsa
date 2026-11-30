#!/usr/bin/env python3
"""Tests for 13_confirmatory_analysis.py and lib/revision_stats.py."""

import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS / "lib"))
import stages  # noqa: E402
import revision_stats as RS  # noqa: E402

CONF = stages.load("13_confirmatory_analysis.py")


def synthetic(effect, seed=3, cohorts=("a", "b"), samples=10):
    """Rows on the confirmatory grid; disagreement adds `effect` to the loss."""
    rng = np.random.default_rng(seed)
    rows = []
    for cohort in cohorts:
        for sample in range(1, samples + 1):
            for level in (55.0, 60.0, 65.0, 70.0):
                conf = rng.normal()
                resampling = rng.normal()
                fraction = rng.normal()
                jsd = rng.normal()
                loss = 0.5 * conf - 0.3 * resampling + 0.2 * fraction + effect * jsd + 0.3 * rng.normal() + level / 100
                rows.append({"cohort": cohort, "sample": sample, "signal": level, "width": 19, "jsd": jsd,
                             "oops_ap": 1 - loss, "zoops_ap": 1 - loss, "oops_conf": conf, "zoops_conf": conf,
                             "oops_resampling": resampling, "zoops_resampling": resampling,
                             "zoops_fraction": fraction})
    return rows


class OutOfSampleTests(unittest.TestCase):
    def test_informative_disagreement_improves_held_out_error(self):
        result = RS.leave_one_cluster_out(synthetic(effect=0.8), "oops", RS.trajectory_cluster)
        self.assertEqual(result["clusters"], 20)
        self.assertGreater(result["delta_r2"], 0.2)
        self.assertLess(result["delta_rmse"], 0)

    def test_noise_disagreement_does_not_improve_held_out_fit(self):
        result = RS.leave_one_cluster_out(synthetic(effect=0.0), "zoops", RS.trajectory_cluster)
        self.assertLess(result["delta_r2"], 0.02)

    def test_held_out_rows_do_not_enter_the_fit(self):
        rows = synthetic(effect=0.5)
        base = RS.leave_one_cluster_out(rows, "oops", RS.trajectory_cluster)
        # Changing y of trajectory (a, 1) must not change that fold's predictions.
        changed = [dict(r, oops_ap=r["oops_ap"] + 5.0) if (r["cohort"], r["sample"]) == ("a", 1) else r for r in rows]
        group = lambda r: (r["cohort"], float(r["signal"]), int(r["width"]))
        columns = ["oops_loss", "oops_conf", "oops_resampling", "jsd"]
        for data in (rows, changed):
            prepared = [dict(r, oops_loss=1 - r["oops_ap"]) for r in data]
            train = [r for r in prepared if (r["cohort"], r["sample"]) != ("a", 1)]
            test = [r for r in prepared if (r["cohort"], r["sample"]) == ("a", 1)]
            tr, te = RS._centre(train, test, columns, group)
            fit = RS._fit(tr[:, 1:], tr[:, 0])
            prediction = RS._predict(fit, te[:, 1:])
            if data is rows:
                reference = prediction
        np.testing.assert_allclose(prediction, reference)
        self.assertEqual(base["n"], len(rows))

    def test_leave_one_cohort_out_needs_pooled_groups(self):
        rows = synthetic(effect=0.5)
        with self.assertRaises(ValueError):
            RS.leave_one_cluster_out(rows, "oops", RS.cohort_cluster)
        result = RS.leave_one_cluster_out(rows, "oops", RS.cohort_cluster, group=RS.pooled_signal_group)
        self.assertEqual(result["clusters"], 2)


class ConfirmatoryRuleTests(unittest.TestCase):
    def test_decision_rule_uses_the_lower_bound(self):
        self.assertEqual(CONF.decision([0.01, 0.4]), "confirmed")
        self.assertEqual(CONF.decision([0.0, 0.4]), "not confirmed")
        self.assertEqual(CONF.decision([-0.2, 0.4]), "not confirmed")

    def test_protocol_digest_ignores_only_the_deviation_log(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "protocol.md"
            path.write_text("# P\nrule A\n\n## Deviations\n\n_(none yet)_\n")
            first = CONF.protocol_digest(path)
            path.write_text("# P\nrule A\n\n## Deviations\n\n1. documented change\n")
            self.assertEqual(CONF.protocol_digest(path), first)
            path.write_text("# P\nrule B\n\n## Deviations\n\n_(none yet)_\n")
            self.assertNotEqual(CONF.protocol_digest(path), first)

    def test_design_check_rejects_incomplete_grids(self):
        rows = synthetic(effect=0.2, cohorts=("ctcf-k562-encsr000ako", "ctcf-gm12878-encsr000dkv"))
        CONF.check_design(rows, list(CONF.COHORTS))
        with self.assertRaises(ValueError):
            CONF.check_design(rows[1:], list(CONF.COHORTS))
        with self.assertRaises(ValueError):
            CONF.check_design([r for r in rows if r["signal"] != 55.0], list(CONF.COHORTS))
        with self.assertRaises(ValueError):
            CONF.check_design(rows, ["ctcf-k562-encsr000ako"])


if __name__ == "__main__":
    unittest.main()
