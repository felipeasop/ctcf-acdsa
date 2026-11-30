#!/usr/bin/env python3
"""Exploratory re-analyses of results/final_analysis_pairs.tsv.

* Held-out gain of adding OOPS-ZOOPS JSD (delta R^2, delta RMSE), leaving out one
  trajectory or one cell line at a time, and effect sizes in AP units.
* Internal indicators (MEME confidence, resampling change, ZOOPS site fraction,
  JSD) compared with the same model: within-cell r, partial r given the others
  with trajectory-bootstrap intervals, in-sample and held-out unique delta R^2.
* One value per trajectory (30 CTCF trajectories): between-trajectory correlation
  of the mean adjusted residuals and a sign test of within-trajectory correlations.
"""
import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
import stages  # noqa: E402
import revision_stats as RS  # noqa: E402
from robustness_io import atomic_json  # noqa: E402

FINAL = stages.load("11_final_analysis.py")

INDICATORS = {"oops": ["oops_conf", "oops_resampling", "jsd"],
              "zoops": ["zoops_conf", "zoops_resampling", "zoops_fraction", "jsd"]}


def _clean(stat):
    return {k: v for k, v in stat.items() if k not in ("residual_y", "residual_d")}


def bootstrap_partial(rows, model, target, controls, boot, seed):
    rng = np.random.default_rng(seed)
    values = []
    for _ in range(boot):
        value = RS.centred_partial(FINAL.resample_trajectories(rows, rng), model, target, controls)["partial_r"]
        if value is not None and math.isfinite(value):
            values.append(value)
    return [float(np.quantile(values, .025)), float(np.quantile(values, .975))]


def out_of_sample(rows, model, cohorts):
    result = {"leave_one_trajectory_out": RS.leave_one_cluster_out(rows, model, RS.trajectory_cluster)}
    if cohorts > 1:
        result["leave_one_cell_line_out"] = RS.leave_one_cluster_out(
            rows, model, RS.cohort_cluster, group=RS.pooled_signal_group)
    return result


def effect_size(rows, model):
    """AP change per 1 SD of within-group JSD, from the full in-sample model."""
    stat = RS.centred_partial(rows, model, "jsd", RS.control_names(model))
    rd, ry = stat["residual_d"], stat["residual_y"]
    slope = float(np.dot(rd, ry) / np.dot(rd, rd))  # slope of loss on JSD given the controls
    groups = [(r["cohort"], float(r["signal"]), int(r["width"])) for r in rows]
    sd = float(RS.centre_within([float(r["jsd"]) for r in rows], groups).std(ddof=1))
    return {"slope_loss_per_jsd": slope, "within_group_sd_jsd": sd, "ap_loss_per_sd_jsd": slope * sd,
            "residual_sd_loss_given_controls": float(ry.std(ddof=1))}


def indicators(rows, model, boot, seed):
    out = {}
    names = INDICATORS[model]
    for k, target in enumerate(names):
        others = [n for n in names if n != target]
        stat = RS.centred_partial(rows, model, target, others)
        oos = RS.leave_one_cluster_out(rows, model, RS.trajectory_cluster, metric=target, controls=others)
        out[target] = dict(_clean(stat),
                           partial_ci95=bootstrap_partial(rows, model, target, others, boot, seed + k),
                           alone=_clean(RS.centred_partial(rows, model, target, [])),
                           loto_delta_r2=oos["delta_r2"], loto_delta_rmse=oos["delta_rmse"],
                           controls=others)
    return out


def fisher_interval(r, n):
    z, se = math.atanh(r), 1 / math.sqrt(n - 3)
    return [math.tanh(z - 1.96 * se), math.tanh(z + 1.96 * se)]


def sign_test_p(positive, n):
    """Two-sided exact binomial test against p = 0.5."""
    k = min(positive, n - positive)
    tail = sum(math.comb(n, i) for i in range(k + 1)) / 2 ** n
    return min(1.0, 2 * tail)


def trajectory_level(rows, model):
    stat = RS.centred_partial(rows, model, "jsd", RS.control_names(model))
    keys = [RS.trajectory_cluster(r) for r in rows]
    trajectories = sorted(set(keys))
    mean_y, mean_d, within = [], [], []
    for t in trajectories:
        idx = [i for i, k in enumerate(keys) if k == t]
        ry, rd = stat["residual_y"][idx], stat["residual_d"][idx]
        mean_y.append(ry.mean())
        mean_d.append(rd.mean())
        within.append(float(np.corrcoef(ry, rd)[0, 1]) if ry.std() and rd.std() else float("nan"))
    between = float(np.corrcoef(mean_d, mean_y)[0, 1])
    valid = [w for w in within if math.isfinite(w)]
    positive = sum(w > 0 for w in valid)
    return {"trajectories": len(trajectories), "pairs": len(rows),
            "between_trajectory_r": between, "between_trajectory_fisher_ci95": fisher_interval(between, len(trajectories)),
            "within_trajectory_r_median": float(np.median(valid)), "within_trajectory_positive": positive,
            "within_trajectory_valid": len(valid), "sign_test_p_two_sided": sign_test_p(positive, len(valid)),
            "note": "The independent units are the trajectories."}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pairs-input", type=Path, default=ROOT / "results/final_analysis_pairs.tsv")
    p.add_argument("--output", type=Path, default=ROOT / "results/revision_analysis.json")
    p.add_argument("--bootstrap", type=int, default=10000)
    p.add_argument("--seed", type=int, default=20261121)
    args = p.parse_args()
    groups = FINAL.read_pairs(args.pairs_input)
    payload = {"schema_version": 1, "status": "exploratory",
               "source": str(args.pairs_input.relative_to(ROOT)) if args.pairs_input.is_relative_to(ROOT) else str(args.pairs_input),
               "bootstrap": {"replicates": args.bootstrap, "seed": args.seed, "interval": "percentile, whole trajectories"},
               "out_of_sample": {}, "effect_size": {}, "indicators": {}, "trajectory_level": {}}
    for analysis in ("ctcf_fine", "ctcf_initial", "gabpa_width"):
        rows = groups[analysis]
        cohorts = len({r["cohort"] for r in rows})
        payload["out_of_sample"][analysis] = {}
        for model in ("oops", "zoops"):
            published = FINAL.conditional_statistic(rows, model)
            payload["out_of_sample"][analysis][model] = dict(in_sample=published, **out_of_sample(rows, model, cohorts))
    for model in ("oops", "zoops"):
        fine = groups["ctcf_fine"]
        payload["effect_size"][model] = effect_size(fine, model)
        payload["indicators"][model] = indicators(fine, model, args.bootstrap, args.seed + (0 if model == "oops" else 10))
        payload["trajectory_level"][model] = trajectory_level(fine, model)
    atomic_json(args.output, payload)
    print(json.dumps({"output": str(args.output)}))


if __name__ == "__main__":
    main()
