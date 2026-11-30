#!/usr/bin/env python3
"""Sensitivity of the fine-range CTCF result to the alignment-overlap fraction.

The motif distance requires alignments covering 80% of the longer motif. Here all
fine-range distances (disagreement and resampling change) are recomputed from the
saved PWMs with fractions 0.6-0.9 and the same model is refitted. Fraction 0.8
must reproduce results/final_analysis_pairs.tsv. Needs the workspace (work/main).
"""
import argparse
import functools
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
import stages  # noqa: E402

FINAL = stages.load("11_final_analysis.py")
COHORTS = ("calu3-development", "a549-encsr035oxa", "mcf7-encsr000ahd")
FIELDS = ("jsd", "tv", "hellinger", "oops_resampling", "zoops_resampling")


def fine_pairs(work, fraction):
    """Reload the fine-range pairs with another overlap fraction.

    result.json stores absolute PWM paths from before the workspace was moved;
    the part after "/work/" is resolved against the current workspace.
    """
    original, parser = FINAL.distance, FINAL.parse_meme_xml
    FINAL.distance = functools.partial(original, fraction=fraction)
    FINAL.parse_meme_xml = lambda path: parser(work.parent.resolve() / str(path).split("/work/", 1)[1])
    try:
        rows = []
        for cohort in COHORTS:
            rows += FINAL.load_pairs(cohort, work / f"results/extensions/fine-{cohort}/evaluation")
        return rows
    finally:
        FINAL.distance, FINAL.parse_meme_xml = original, parser


def check_reproduces_published(rows, published):
    key = lambda r: (r["cohort"], int(r["sample"]), float(r["signal"]), int(r["width"]))
    new = {key(r): r for r in rows}
    old = {key(r): r for r in published}
    if new.keys() != old.keys():
        raise SystemExit("fraction 0.8 does not recover the published pair set")
    worst = max(abs(new[k][f] - old[k][f]) for k in old for f in FIELDS)
    if worst > 1e-9:
        raise SystemExit(f"fraction 0.8 does not reproduce the published distances (max diff {worst})")
    return worst


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, default=ROOT / "work/main")
    p.add_argument("--published-pairs", type=Path, default=ROOT / "results/final_analysis_pairs.tsv")
    p.add_argument("--fractions", type=float, nargs="+", default=[.6, .7, .8, .9])
    p.add_argument("--output", type=Path, default=ROOT / "results/revision_overlap_sensitivity.json")
    p.add_argument("--bootstrap", type=int, default=10000)
    p.add_argument("--seed", type=int, default=20260925)
    args = p.parse_args()
    published = FINAL.read_pairs(args.published_pairs)["ctcf_fine"]
    payload = {"schema_version": 1, "status": "exploratory",
               "analysis": "ctcf_fine", "bootstrap": {"replicates": args.bootstrap, "seed": args.seed},
               "published_fraction": .8, "fractions": {}}
    for fraction in args.fractions:
        rows = fine_pairs(args.work, fraction)
        entry = {"pairs": len(rows), "mean_jsd": float(np.mean([r["jsd"] for r in rows]))}
        if abs(fraction - .8) < 1e-12:
            entry["max_abs_diff_vs_published"] = check_reproduces_published(rows, published)
        for model in ("oops", "zoops"):
            entry[model] = FINAL.summarize(rows, model, boot=args.bootstrap, seed=args.seed)
            entry[model]["by_metric_partial_r"] = {m: FINAL.conditional_statistic(rows, model, m)["partial_r"]
                                                   for m in ("jsd", "tv", "hellinger")}
        payload["fractions"][f"{fraction:g}"] = entry
    FINAL.atomic_json(args.output, payload)
    print(json.dumps({"output": str(args.output),
                      "partial_r": {f: {m: round(v[m]["partial_r"], 3) for m in ("oops", "zoops")}
                                    for f, v in payload["fractions"].items()}}))


if __name__ == "__main__":
    main()
