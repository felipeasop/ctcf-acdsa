#!/usr/bin/env python3
"""Choose the fine-grid levels of each factor from its broad-grid evaluation."""
import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
import stages  # noqa: E402

EXTRA = stages.load("15_extra_cohorts_analysis.py")
BROAD = (100.0, 75.0, 50.0, 25.0, 10.0, 0.0)
CTCF_CHECK = ("calu3-development", "a549-encsr035oxa", "mcf7-encsr000ahd")


def select_window(mean_ap):
    """Largest drop between consecutive broad levels; ties go to the higher pair."""
    drops = [(mean_ap[high] - mean_ap[low], high, low) for high, low in zip(BROAD, BROAD[1:])]
    best = max(d for d, _, _ in drops)
    _, high, low = next(x for x in drops if x[0] == best)
    step = (high - low) / 5
    return {"upper": high, "lower": low, "drop": best, "levels": [low + step * k for k in range(4, 0, -1)]}


def decide(desc):
    if set(desc) != {"oops", "zoops"} or any({f"{x:g}" for x in BROAD} != set(desc[m]) for m in desc):
        raise ValueError("evaluation does not cover the broad grid for both models")
    mean_ap = {x: (desc["oops"][f"{x:g}"]["mean_ap"] + desc["zoops"][f"{x:g}"]["mean_ap"]) / 2 for x in BROAD}
    recovered = {m: f"{desc[m]['100']['reference_matches']}/{desc[m]['100']['n']}" for m in desc}
    eligible = all(desc[m]["100"]["n"] == 10 and desc[m]["100"]["reference_matches"] == 10 for m in desc)
    return {"reference_at_100": recovered, "eligible": eligible,
            "mean_ap": {f"{x:g}": v for x, v in mean_ap.items()}, "window": select_window(mean_ap)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, default=ROOT / "work/main")
    p.add_argument("--output", type=Path, default=ROOT / "results/revision_fine_windows.json")
    args = p.parse_args()
    payload = {"schema_version": 1, "status": "exploratory; rule fixed 2026-11-23", "factors": {}, "ctcf_rule_check": {}}
    for spec in EXTRA.factor_rows():
        evaluation = args.work / "night" / spec["cohort"] / "results" / spec["cohort"] / "evaluation"
        description = EXTRA.descriptive(evaluation, spec["minimum_overlap"])
        payload["factors"][spec["cohort"]] = dict(decide(description), factor=spec["factor"])
    for cohort in CTCF_CHECK:
        evaluation = args.work / "results" / cohort / "evaluation"
        payload["ctcf_rule_check"][cohort] = decide(EXTRA.descriptive(evaluation, 10))["window"]
    EXTRA.atomic_json(args.output, payload, overwrite=True)
    print(json.dumps({"windows": {c: v["window"]["levels"] for c, v in payload["factors"].items() if v["eligible"]},
                      "not_eligible": [c for c, v in payload["factors"].items() if not v["eligible"]],
                      "ctcf_rule_check": {c: [v["lower"], v["upper"]] for c, v in payload["ctcf_rule_check"].items()}}))


if __name__ == "__main__":
    main()
