#!/usr/bin/env python3
"""Confirmatory CTCF analysis (K562 and GM12878, 55-70% signal).

Primary: pooled adjusted partial r between OOPS-ZOOPS JSD and AP loss, for OOPS
and ZOOPS, with a 95% percentile interval from 10,000 resamples of complete
trajectories (seed 20260925). Confirmed if the lower bound is above zero.

Secondary: partial r per cohort; leave-one-trajectory-out delta R^2 and delta
RMSE; transfer of the model fitted on the three original fine-range CTCF cohorts
(results/final_analysis_pairs.tsv) to each new cohort, without refitting.

Uses the estimators of 11_final_analysis.py.
"""
import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
import stages  # noqa: E402
from revision_stats import leave_one_cluster_out, trajectory_cluster  # noqa: E402
from robustness_io import atomic_json  # noqa: E402

FINAL = stages.load("11_final_analysis.py")

PROTOCOL = ROOT / "docs/CONFIRMATORY_PROTOCOL.md"
PROTOCOL_FIXED = "2026-11-21"
COHORTS = ("ctcf-k562-encsr000ako", "ctcf-gm12878-encsr000dkv")
ORIGINAL_CTCF = ("calu3-development", "a549-encsr035oxa", "mcf7-encsr000ahd")
LEVELS = {55.0, 60.0, 65.0, 70.0}
TRAJECTORIES = 10
PAIR_FIELDS = [f for f in FINAL.PAIR_FIELDS if f != "analysis"]


def protocol_digest(path=PROTOCOL):
    """SHA-256 of the protocol text before the Deviations section."""
    text = path.read_text()
    rules = text.split("\n## Deviations", 1)[0]
    return hashlib.sha256(rules.encode()).hexdigest()


def decision(interval):
    return "confirmed" if interval[0] > 0 else "not confirmed"


def check_design(rows, cohorts):
    found = {r["cohort"] for r in rows}
    if found != set(cohorts):
        raise ValueError(f"cohorts in data {sorted(found)} differ from {sorted(cohorts)}")
    for cohort in cohorts:
        sub = [r for r in rows if r["cohort"] == cohort]
        if {float(r["signal"]) for r in sub} != LEVELS:
            raise ValueError(f"{cohort}: levels must be exactly 55/60/65/70")
        trajectories = {int(r["sample"]) for r in sub}
        if len(trajectories) != TRAJECTORIES:
            raise ValueError(f"{cohort}: {len(trajectories)} trajectories, expected {TRAJECTORIES}")
        if len(sub) != len(trajectories) * len(LEVELS):
            raise ValueError(f"{cohort}: incomplete trajectory-by-level grid")


def analyse(rows, original_fine, bootstrap, seed):
    cohorts = sorted({r["cohort"] for r in rows})
    out = {"primary": {}, "by_cohort": {}, "loto_out_of_sample": {}, "direct_transfer": {}}
    for model, hypothesis in (("oops", "H1"), ("zoops", "H2")):
        summary = FINAL.summarize(rows, model, boot=bootstrap, seed=seed)
        out["primary"][model] = dict(summary, hypothesis=hypothesis,
                                     decision=decision(summary["partial_ci95"]) if bootstrap else None)
        out["by_cohort"][model] = {c: FINAL.conditional_statistic([r for r in rows if r["cohort"] == c], model)
                                   for c in cohorts}
        out["loto_out_of_sample"][model] = leave_one_cluster_out(rows, model, trajectory_cluster)
        out["direct_transfer"][model] = {
            c: FINAL.frozen_transfer(original_fine, [r for r in rows if r["cohort"] == c], model) for c in cohorts}
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, default=ROOT / "work/main")
    p.add_argument("--evaluation-subdir", default="results/evaluation",
                   help="below work/confirmatory/<cohort>/; 'smoke/evaluation' for the smoke test")
    p.add_argument("--cohorts", nargs="+", default=list(COHORTS))
    p.add_argument("--pairs-input", type=Path, help="reanalyse a compact pairs TSV instead of MEME outputs")
    p.add_argument("--original-pairs", type=Path, default=ROOT / "results/final_analysis_pairs.tsv")
    p.add_argument("--output", type=Path, default=ROOT / "results/confirmatory_analysis.json")
    p.add_argument("--pairs-output", type=Path, default=ROOT / "results/confirmatory_pairs.tsv")
    p.add_argument("--bootstrap", type=int, default=10000)
    p.add_argument("--seed", type=int, default=20260925)
    args = p.parse_args()

    original = FINAL.read_pairs(args.original_pairs)["ctcf_fine"]
    if {r["cohort"] for r in original} != set(ORIGINAL_CTCF):
        raise SystemExit("original fine-range table does not contain the three published CTCF cohorts")
    rows = []
    if args.pairs_input:
        with args.pairs_input.open() as handle:
            for raw in csv.DictReader(handle, delimiter="\t"):
                row = {k: v if k == "cohort" else int(v) if k in ("sample", "width") else float(v)
                       for k, v in raw.items() if v != ""}
                if row["cohort"] in args.cohorts:
                    rows.append(row)
    else:
        for cohort in args.cohorts:
            rows += FINAL.load_pairs(cohort, args.work / "confirmatory" / cohort / args.evaluation_subdir)
    check_design(rows, args.cohorts)
    if set(args.cohorts) & set(ORIGINAL_CTCF):
        raise SystemExit("confirmatory cohorts must be new data")

    result = analyse(rows, original, args.bootstrap, args.seed)
    payload = {"schema_version": 1,
               "status": f"confirmatory (protocol fixed {PROTOCOL_FIXED})",
               "protocol": {"file": str(PROTOCOL.relative_to(ROOT)), "fixed": PROTOCOL_FIXED, "sha256": protocol_digest()},
               "cohorts": sorted({r["cohort"] for r in rows}),
               "pairs": len(rows),
               "trajectories": len({trajectory_cluster(r) for r in rows}),
               "bootstrap": {"replicates": args.bootstrap, "seed": args.seed, "interval": "percentile"},
               **result}
    FINAL.atomic_tsv(args.pairs_output, rows, PAIR_FIELDS)
    atomic_json(args.output, payload)
    print(json.dumps({"output": str(args.output), "status": payload["status"], "pairs": len(rows),
                      "decisions": {m: v["decision"] for m, v in result["primary"].items()}}))


if __name__ == "__main__":
    main()
