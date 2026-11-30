#!/usr/bin/env python3
"""Exploratory analyses of the cohorts added after the first submission.

* Additional factors on the 100-0% grid (manifests/factor_peak_sets.tsv):
  AP and reference recovery by level, the partial r of 11_final_analysis.py with
  trajectory-bootstrap interval, and leave-one-trajectory-out delta R^2.
* Fine grids of CEBPB and USF1: the same statistics on the fine levels.
* Calu-3 with GC tolerance 0.10 on the 55-70% grid, compared with the original
  Calu-3 run (0.05) and pooled with A549 and MCF-7.
"""
import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
import stages  # noqa: E402
import revision_stats as RS  # noqa: E402
from experiments import recovers_reference  # noqa: E402
from robustness_io import atomic_json  # noqa: E402

FINAL = stages.load("11_final_analysis.py")


def factor_rows():
    with (ROOT / "manifests/factor_peak_sets.tsv").open() as handle:
        return [{"cohort": r["cohort"], "factor": r["factor"], "minimum_overlap": int(r["minimum_overlap"])}
                for r in csv.DictReader(handle, delimiter="\t")]


def descriptive(evaluation, minimum_overlap):
    metrics = [r for r in csv.DictReader((evaluation / "metrics.tsv").open(), delimiter="\t")
               if not int(r["order_repeat"]) and not int(r["meme_repeat"]) and not int(r["input_repeat"])]
    out = {}
    for model in sorted({r["model"] for r in metrics}):
        out[model] = {}
        for level in sorted({float(r["signal_percent"]) for r in metrics}, reverse=True):
            sel = [r for r in metrics if r["model"] == model and float(r["signal_percent"]) == level]
            hits = sum(recovers_reference(json.loads((evaluation / r["evaluation_id"] / "result.json").read_text())["tomtom"],
                                          minimum_overlap) for r in sel)
            out[model][f"{level:g}"] = {"n": len(sel), "mean_ap": float(np.mean([float(r["ap"]) for r in sel])),
                                        "mean_auroc": float(np.mean([float(r["auroc"]) for r in sel])),
                                        "reference_matches": hits}
    return out


def statistics(rows, boot, seed):
    out = {}
    for k, model in enumerate(("oops", "zoops")):
        summary = FINAL.summarize(rows, model, boot=boot, seed=seed + k)
        summary["loto_out_of_sample"] = {key: value for key, value in
                                         RS.leave_one_cluster_out(rows, model, RS.trajectory_cluster).items()
                                         if key != "folds"}
        out[model] = summary
    return out


def fine_grid(work, spec, boot, seed):
    """Statistics on a factor's fine grid, or None when that grid was not run."""
    evaluation = work / "night" / spec["cohort"] / "fine/results/evaluation"
    if not (evaluation / "metrics.tsv").is_file():
        return None
    rows = FINAL.load_pairs(spec["cohort"], evaluation)
    return rows, {"pairs": len(rows), "trajectories": len({RS.trajectory_cluster(r) for r in rows}),
                  "descriptive": descriptive(evaluation, spec["minimum_overlap"]),
                  "statistics": statistics(rows, boot, seed)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, default=ROOT / "work/main")
    p.add_argument("--published-pairs", type=Path, default=ROOT / "results/final_analysis_pairs.tsv")
    p.add_argument("--output", type=Path, default=ROOT / "results/revision_extra_cohorts.json")
    p.add_argument("--pairs-output", type=Path, default=ROOT / "results/revision_extra_pairs.tsv")
    p.add_argument("--bootstrap", type=int, default=10000)
    p.add_argument("--seed", type=int, default=20261122)
    args = p.parse_args()
    payload = {"schema_version": 1, "status": "exploratory",
               "bootstrap": {"replicates": args.bootstrap, "seed": args.seed}, "factors": {}}
    all_rows = []
    for spec in factor_rows():
        cohort = spec["cohort"]
        evaluation = args.work / "night" / cohort / "results" / cohort / "evaluation"
        rows = FINAL.load_pairs(cohort, evaluation)
        all_rows += [dict(r, analysis=f"factor_{spec['factor']}") for r in rows]
        payload["factors"][cohort] = {"factor": spec["factor"], "status": "complete", "pairs": len(rows),
                                      "trajectories": len({RS.trajectory_cluster(r) for r in rows}),
                                      "descriptive": descriptive(evaluation, spec["minimum_overlap"]),
                                      "broad_grid": statistics(rows, args.bootstrap, args.seed)}
        fine = fine_grid(args.work, spec, args.bootstrap, args.seed + 200)
        if fine:
            all_rows += [dict(r, analysis=f"factor_fine_{spec['factor']}") for r in fine[0]]
            payload["factors"][cohort]["fine_grid"] = fine[1]
    new = FINAL.load_pairs("calu3-development", args.work / "sensitivity/calu3-gc010/results/evaluation")
    all_rows += [dict(r, analysis="calu3_gc010_fine") for r in new]
    fine = FINAL.read_pairs(args.published_pairs)["ctcf_fine"]
    published = [r for r in fine if r["cohort"] == "calu3-development"]
    pooled = [r for r in fine if r["cohort"] != "calu3-development"] + new
    payload["calu3_gc010"] = {
        "pairs": len(new),
        "gc010": {m: FINAL.conditional_statistic(new, m) for m in ("oops", "zoops")},
        "published_gc005": {m: FINAL.conditional_statistic(published, m) for m in ("oops", "zoops")},
        "pooled_fine_with_gc010_calu3": statistics(pooled, args.bootstrap, args.seed + 100)}
    fields = ["analysis"] + [f for f in FINAL.PAIR_FIELDS if f != "analysis"]
    FINAL.atomic_tsv(args.pairs_output, all_rows, fields, overwrite=True)
    atomic_json(args.output, payload, overwrite=True)
    print(json.dumps({"output": str(args.output), "factors": len(payload["factors"]), "calu3_gc010_pairs": len(new)}))


if __name__ == "__main__":
    main()
