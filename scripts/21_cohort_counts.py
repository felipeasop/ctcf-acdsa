#!/usr/bin/env python3
"""Accessions and train/test peak counts of every cohort (Table I).

Reads manifests/*.tsv and each cohort's split summary in the workspace, and checks
the four original cohorts against the counts of the first version of Table I.
"""
import argparse
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PUBLISHED = {  # first version of Table I (train, test)
    "calu3-development": (27514, 6889), "a549-encsr035oxa": (35397, 8865),
    "mcf7-encsr000ahd": (44776, 11197), "gabpa-a549-encsr000bpy": (13823, 3452),
}
GROUPS = (("external_peak_sets.tsv", "published", "manifests/{c}/splits"),
          ("confirmatory_peak_sets.tsv", "confirmatory", "confirmatory/{c}/manifests/splits"),
          ("factor_peak_sets.tsv", "extension", "night/{c}/manifests/splits"))


def rows(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, default=ROOT / "work/main")
    p.add_argument("--output", type=Path, default=ROOT / "results/revision_cohort_counts.json")
    args = p.parse_args()
    sources = [(ROOT / "manifests" / name, role, pattern) for name, role, pattern in GROUPS]
    cohorts = {}
    for manifest, role, pattern in sources:
        for row in rows(manifest):
            c = row["cohort"]
            split = json.loads((args.work / pattern.format(c=c) / "ctcf_train_test.json").read_text())
            counts = split["interval_counts"]
            cohorts[c] = {"role": role, "factor": row.get("factor") or ("GABPA" if c.startswith("gabpa") else "CTCF"),
                          "biosample": row["biosample"], "experiment": row["experiment"], "peak_file": row["peak_accession"],
                          "md5": row["md5"], "train": counts["train"], "test": counts["test"]}
    for c, (train, test) in PUBLISHED.items():
        got = (cohorts[c]["train"], cohorts[c]["test"])
        if got != (train, test):
            raise SystemExit(f"{c}: counts {got} differ from the submitted Table I {(train, test)}")
    payload = {"schema_version": 1, "status": "bookkeeping (no statistics)", "published_table_check": "ok", "cohorts": cohorts}
    args.output.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"output": str(args.output), "cohorts": len(cohorts), "published_table_check": "ok"}))


if __name__ == "__main__":
    main()
