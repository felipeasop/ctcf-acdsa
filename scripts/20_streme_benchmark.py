#!/usr/bin/env python3
"""STREME on the existing trajectories.

One motif of the cohort's width per primary input, scored like the MEME motifs (same
held-out sequences, scorer, pseudocount and TOMTOM criteria). Runs are resumable and
stored under work/main/streme; summaries go to results/revision_streme*.
"""
import argparse
import csv
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from experiments import recovers_reference, tomtom_rows  # noqa: E402
from meme_suite import meme_program  # noqa: E402
from motif_scoring import apply_pwm_pseudocount, parse_markov, score_fasta_numpy  # noqa: E402
from robustness_io import atomic_json, atomic_tsv  # noqa: E402
from robustness_metrics import auroc, average_precision  # noqa: E402

CTCF = ("calu3-development", "a549-encsr035oxa", "mcf7-encsr000ahd")
CONFIRMATORY = ("ctcf-k562-encsr000ako", "ctcf-gm12878-encsr000dkv")


def analyses(work):
    """Completed MEME grids and the inputs needed to score STREME the same way."""
    out = []
    def add(name, plan, processed, evaluation, reference, overlap):
        out.append({"analysis": name, "plan": plan, "datasets": processed / "datasets",
                    "background": processed / "background/train_negatives_markov2.txt",
                    "meme_evaluation": evaluation, "reference": ROOT / "references" / reference, "minimum_overlap": overlap})
    for c in CTCF:
        p = work / "data/processed" / c
        add(f"broad_{c}", p / "trajectories/plan.json", p, work / "results" / c / "evaluation", "CTCF_full.meme", 10)
        add(f"fine_{c}", work / "extensions" / f"fine-{c}/plan.json", p,
            work / "results/extensions" / f"fine-{c}/evaluation", "CTCF_full.meme", 10)
    c = "gabpa-a549-encsr000bpy"
    p = work / "data/processed" / c
    add(f"broad_{c}", p / "trajectories/plan.json", p, work / "results" / c / "evaluation", "GABPA_MA0062.4.meme", 8)
    for c in CONFIRMATORY:
        p = work / "confirmatory" / c / "data/processed"
        add(f"confirmatory_{c}", p / "trajectories/plan.json", p, work / "confirmatory" / c / "results/evaluation", "CTCF_full.meme", 10)
    with (ROOT / "manifests/factor_peak_sets.tsv").open() as handle:
        factors = [(r["cohort"], r["reference_file"], int(r["minimum_overlap"])) for r in csv.DictReader(handle, delimiter="\t")]
    for c, reference, overlap in factors:
        base = work / "night" / c
        p = base / "data/processed" / c
        add(f"broad_{c}", p / "trajectories/plan.json", p, base / "results" / c / "evaluation", reference, overlap)
        if (base / "fine/results/evaluation/metrics.tsv").is_file():
            add(f"fine_{c}", base / "fine/trajectories/plan.json", p, base / "fine/results/evaluation", reference, overlap)
    return out


def parse_streme_text(path):
    """First motif of a STREME MEME-format text file: (PWM rows, sites), at the width STREME reports."""
    lines = path.read_text().splitlines()
    for k, line in enumerate(lines):
        if line.startswith("letter-probability matrix"):
            found = re.search(r"\bw=\s*(\d+).*\bnsites=\s*([0-9.eE+-]+)", line)
            if not found:
                raise ValueError(f"unexpected STREME motif header: {line}")
            width = int(found.group(1))
            rows = [tuple(float(x) for x in row.split()) for row in lines[k + 1:k + 1 + width]]
            if len(rows) != width or any(len(r) != 4 or abs(sum(r) - 1) > 1e-3 or min(r) < 0 for r in rows):
                raise ValueError(f"invalid STREME PWM: {path}")
            total = [sum(r) for r in rows]
            return tuple(tuple(x / t for x in r) for r, t in zip(rows, total)), float(found.group(2))
    return None, None


def tasks_for(spec, limit=None):
    plan = json.loads(spec["plan"].read_text())
    tasks = []
    for t in sorted(plan["tasks"], key=lambda t: (t["sample"], -float(t["signal_percent"]))):
        if t["model"] != "oops" or t.get("input_repeat", 0) != 0:
            continue
        fasta = spec["plan"].parent / t["trajectory"] / Path(t["input"]).name
        if not fasta.is_file():
            raise FileNotFoundError(fasta)
        tasks.append({"sample": int(t["sample"]), "signal": float(t["signal_percent"]), "width": int(t["width"]),
                      "seed": int(t["meme_seed"]), "input": str(fasta)})
    return tasks[:limit] if limit else tasks


def run_one(job):
    spec, task, output, streme, tomtom, env = job
    run_id = f"sample_{task['sample']:02d}_signal_{task['signal']:g}"
    target = Path(output) / spec["analysis"] / run_id
    if (target / "result.json").is_file():
        return json.loads((target / "result.json").read_text())
    target.parent.mkdir(parents=True, exist_ok=True)
    temporary = Path(tempfile.mkdtemp(prefix=f".{run_id}.", dir=target.parent))
    try:
        command = [streme, "--p", task["input"], "--oc", str(temporary / "streme"), "--dna", "--w", str(task["width"]),
                   "--nmotifs", "1", "--order", "2", "--bfile", str(spec["background"]), "--seed", str(task["seed"])]
        with (temporary / "stdout.log").open("w") as out, (temporary / "stderr.log").open("w") as err:
            subprocess.run(command, stdout=out, stderr=err, check=True, timeout=1800, env=env)
        text = temporary / "streme/streme.txt"
        matrix, sites = parse_streme_text(text)
        result = {"analysis": spec["analysis"], **{k: task[k] for k in ("sample", "signal", "width", "seed")}}
        if matrix is None:
            result.update(status="no_motif", motif_width=None, ap=None, auroc=None, reference_match=False)
        else:
            background = parse_markov(Path(spec["background"]), 2)
            scored = apply_pwm_pseudocount(matrix, sites, .5)
            pos = score_fasta_numpy(Path(spec["datasets"]) / "test_positives.fa", scored, background, 2)
            neg = score_fasta_numpy(Path(spec["datasets"]) / "test_negatives.fa", scored, background, 2)
            labels, values = [1] * len(pos) + [0] * len(neg), [s for _, s in pos + neg]
            tomtom_command = [tomtom, "-oc", str(temporary / "tomtom"), "-no-ssc", "-verbosity", "1",
                              "-min-overlap", str(spec["minimum_overlap"]), "-dist", "pearson", "-thresh", "1",
                              str(text), str(spec["reference"])]
            with (temporary / "tomtom.log").open("w") as log:
                subprocess.run(tomtom_command, stdout=log, stderr=subprocess.STDOUT, check=True, timeout=120, env=env)
            hits = tomtom_rows(temporary / "tomtom/tomtom.tsv")
            result.update(status="complete", motif_width=len(matrix), ap=average_precision(labels, values), auroc=auroc(labels, values), sites=sites,
                          reference_match=recovers_reference(hits, spec["minimum_overlap"]))
        atomic_json(temporary / "result.json", result)
        os.replace(temporary, target)
        return result
    except Exception as exc:
        failure = target.parent / "failures"
        failure.mkdir(exist_ok=True)
        (failure / f"{run_id}.txt").write_text(f"{type(exc).__name__}: {exc}\n")
        shutil.rmtree(temporary, ignore_errors=True)
        return {"analysis": spec["analysis"], "sample": task["sample"], "signal": task["signal"], "status": "failed"}


def meme_primary(evaluation, minimum_overlap):
    out = {}
    for r in csv.DictReader((evaluation / "metrics.tsv").open(), delimiter="\t"):
        if int(r["order_repeat"]) or int(r["meme_repeat"]) or int(r.get("input_repeat") or 0):
            continue
        result = json.loads((evaluation / r["evaluation_id"] / "result.json").read_text())
        hit = recovers_reference(result["tomtom"], minimum_overlap)
        out[(int(r["sample"]), float(r["signal_percent"]), r["model"], int(r["motif_width"]))] = (float(r["ap"]), hit)
    return out


def summarize(rows, meme, boot, seed):
    """AP and reference recovery by level; paired STREME-MEME difference with a trajectory bootstrap."""
    usable = [r for r in rows if r["status"] == "complete"]
    levels = {}
    for level in sorted({r["signal"] for r in rows}, reverse=True):
        sel = [r for r in usable if r["signal"] == level]
        entry = {"n": len(sel), "no_motif": sum(r["status"] == "no_motif" and r["signal"] == level for r in rows)}
        if sel:
            entry.update(streme_ap=float(np.mean([r["ap"] for r in sel])), streme_reference=sum(r["reference_match"] for r in sel))
            for model in ("oops", "zoops"):
                m = [meme[(r["sample"], level, model, r["width"])] for r in sel]
                entry[f"{model}_ap"] = float(np.mean([x[0] for x in m]))
                entry[f"{model}_reference"] = sum(x[1] for x in m)
        levels[f"{level:g}"] = entry
    differences = {}
    rng = np.random.default_rng(seed)
    for model in ("oops", "zoops"):
        per = {}
        for r in usable:
            per.setdefault(r["sample"], []).append(r["ap"] - meme[(r["sample"], r["signal"], model, r["width"])][0])
        values = np.asarray([np.mean(v) for _, v in sorted(per.items())])
        draws = rng.choice(values, size=(boot, len(values)), replace=True).mean(axis=1)
        differences[model] = {"mean_ap_difference": float(values.mean()),
                              "ci95": [float(np.quantile(draws, .025)), float(np.quantile(draws, .975))],
                              "trajectories": len(values)}
    return {"by_level": levels, "streme_minus_meme": differences}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, default=ROOT / "work/main")
    p.add_argument("--jobs", type=int, default=10)
    p.add_argument("--limit", type=int, help="smoke test: first N runs of each selected analysis; writes no compact results")
    p.add_argument("--only", nargs="+", help="restrict to these analysis names")
    p.add_argument("--bootstrap", type=int, default=10000)
    p.add_argument("--seed", type=int, default=20261123)
    p.add_argument("--output", type=Path, default=ROOT / "results/revision_streme.json")
    p.add_argument("--runs-output", type=Path, default=ROOT / "results/revision_streme_runs.tsv")
    args = p.parse_args()
    specs = [s for s in analyses(args.work) if not args.only or s["analysis"] in args.only]
    if args.only and {s["analysis"] for s in specs} != set(args.only):
        p.error("unknown analysis in --only")
    tomtom, env = meme_program("tomtom")
    streme = str(Path(shutil.which("streme")).resolve())
    output = args.work / "streme"
    jobs = []
    for spec in specs:
        missing = [k for k in ("plan", "background", "meme_evaluation") if not Path(spec[k]).exists()]
        if missing:
            raise SystemExit(f"{spec['analysis']}: missing {missing}")
        tasks = tasks_for(spec, args.limit)
        jobs += [(spec, task, str(output), streme, str(tomtom), env) for task in tasks]
    print(json.dumps({"analyses": len(specs), "runs": len(jobs)}), flush=True)
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        results = list(pool.map(run_one, jobs, chunksize=1))
    failed = [r for r in results if r["status"] == "failed"]
    counts = {s: sum(r["status"] == s for r in results) for s in ("complete", "no_motif", "failed")}
    print(json.dumps(counts), flush=True)
    if failed:
        raise SystemExit(f"{len(failed)} STREME runs failed; rerun to resume (see {output}/*/failures)")
    if args.limit:
        return
    payload = {"schema_version": 1, "status": "exploratory (extension protocol)", "method": "STREME 5.5.9",
               "bootstrap": {"replicates": args.bootstrap, "seed": args.seed}, "counts": counts, "analyses": {}}
    for spec in specs:
        rows = [r for r in results if r["analysis"] == spec["analysis"]]
        meme = meme_primary(spec["meme_evaluation"], spec["minimum_overlap"])
        payload["analyses"][spec["analysis"]] = summarize(rows, meme, args.bootstrap, args.seed)
    fields = ["analysis", "sample", "signal", "width", "motif_width", "seed", "status", "ap", "auroc", "sites", "reference_match"]
    atomic_tsv(args.runs_output, [{**{f: r.get(f, "") for f in fields}, "motif_width": r.get("motif_width", r.get("width"))} for r in results], fields, overwrite=True)
    atomic_json(args.output, payload, overwrite=True)
    print(json.dumps({"output": str(args.output), "runs": len(results)}))


if __name__ == "__main__":
    main()
