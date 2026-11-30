#!/usr/bin/env python3
"""Make paired nested FASTAs and a discovery plan with separate random streams."""
import argparse
import hashlib
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from fasta_utils import read_fasta
from robustness_io import atomic_json, atomic_tsv, atomic_write, read_tsv
from experiments import cohort_settings


def seed_for(base, stream, sample, repeat=0):
    text = f"{base}:{stream}:{sample}:{repeat}"
    return int.from_bytes(hashlib.sha256(text.encode()).digest()[:4], "big") % 2147483647


def nested_records(selected, pairs, positives, negatives, order_seed, level):
    size = len(selected)
    positive_count = round(size * level / 100)
    if abs(positive_count - size * level / 100) > 1e-8:
        raise ValueError("signal level cannot be represented exactly at this sample size")
    order = list(range(size))
    random.Random(order_seed).shuffle(order)
    replaced = set(order[:size - positive_count])
    records, manifest = [], []
    ranks = {slot: rank for rank, slot in enumerate(order)}
    for slot, pos_id in enumerate(selected):
        neg_id = pairs[pos_id]
        source = "negative" if slot in replaced else "positive"
        source_id = neg_id if source == "negative" else pos_id
        sequence = negatives[neg_id] if source == "negative" else positives[pos_id]
        records.append((f">slot_{slot:04d}|{source}|{source_id}", sequence))
        manifest.append({"slot": slot, "replacement_rank": ranks[slot], "positive_id": pos_id,
                         "negative_id": neg_id, "source": source, "source_id": source_id})
    return records, manifest


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--datasets", type=Path, required=True)
    p.add_argument("--pairs", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--cohort", required=True)
    p.add_argument("--config", type=Path, default=Path(__file__).resolve().parents[1] / "config/design.json")
    p.add_argument("--allow-partial-levels", action="store_true",
                   help="Allow grids without the 0% and 100% levels")
    args = p.parse_args()
    generate_cohort(args, json.loads(args.config.read_text()))


def generate_cohort(args, config):
    """Plan independent random streams while retaining paired nested inputs."""
    d = config["trajectories"]
    # The width comes from the target reference.
    discovery, target = cohort_settings(config, args.cohort)
    levels = d["levels_percent"]
    if len(set(levels)) != len(levels) or any(not 0 <= x <= 100 for x in levels):
        raise ValueError("signal levels must be unique and within [0, 100]")
    if not args.allow_partial_levels and not {0, 100} <= set(levels):
        raise ValueError("include both endpoints")
    if d.get("input_repeats", 1) not in (1, 2):
        raise ValueError("input_repeats must be 1 (primary only) or 2 (primary and resampled)")
    positives = {h[1:].split()[0]: s for h, s in read_fasta(args.datasets / "train_positives.fa")}
    negatives = {h[1:].split()[0]: s for h, s in read_fasta(args.datasets / "train_negatives.fa")}
    pair_rows = [r for r in read_tsv(args.pairs) if r["split"] == "train" and int(r["negative_index"]) == 1]
    pairs = {r["positive_id"]: r["negative_id"] for r in pair_rows}
    if len(pairs) != len(pair_rows) or not set(pairs) <= positives.keys() or not set(pairs.values()) <= negatives.keys():
        raise ValueError("inconsistent or duplicate training pairs")
    if not 0 < d["sample_size"] <= len(pairs) or d["samples"] < 1:
        raise ValueError("invalid trajectory sample size/count")
    args.output.mkdir(parents=True, exist_ok=False)
    tasks = []
    for sample, input_repeat in ((s, r) for s in range(1, d["samples"] + 1)
                                 for r in range(d.get("input_repeats", 1))):
        sample_seed = seed_for(d["sample_seed"], "sample", sample, input_repeat)
        selected = random.Random(sample_seed).sample(sorted(pairs), d["sample_size"])
        order_seed = seed_for(d["order_seed"], "replacement", sample, input_repeat)
        meme_seed = seed_for(d["meme_seed"], "meme", sample)
        trajectory = f"sample_{sample:02d}_input_{input_repeat:02d}_order_00"
        for level in levels:
            fasta = args.output / trajectory / f"signal_{level:g}.fa"
            records, manifest = nested_records(selected, pairs, positives, negatives, order_seed, level)
            atomic_write(fasta, lambda f, records=records: f.writelines(f"{h}\n{s}\n" for h, s in records))
            atomic_tsv(Path(str(fasta) + ".tsv"), manifest, list(manifest[0]))
            for model in ("oops", "zoops"):
                tasks.append({"cohort": args.cohort, "factor": target["factor"], "sample": sample, "trajectory": trajectory,
                    "input_repeat": input_repeat, "order_repeat": 0, "meme_repeat": 0, "signal_percent": level,
                    "sample_seed": sample_seed, "order_seed": order_seed, "meme_seed": meme_seed,
                    "model": model, "input": str(fasta.resolve()), "sample_size": d["sample_size"], **discovery})
    atomic_json(args.output / "plan.json", {"schema_version": 2, "config": config,
        "inputs": [str(p.resolve()) for p in (args.pairs, args.datasets / "train_positives.fa", args.datasets / "train_negatives.fa")],
        "tasks": tasks})
    print(json.dumps({"discovery_tasks": len(tasks), "plan": str(args.output / "plan.json"), "executed": 0}))


if __name__ == "__main__":
    main()
