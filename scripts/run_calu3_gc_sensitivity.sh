#!/usr/bin/env bash
# Calu-3 fine range (55-70%) with GC tolerance 0.10, as in the other cohorts, instead of 0.05.
# Same split, seeds, peaks and replacement order as the original fine run; only the controls change.
#
#   bash scripts/run_calu3_gc_sensitivity.sh prepare|smoke|full
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ROOT=$(cd "$SCRIPT_DIR/.." && pwd)
WORK=${WORK:-"$ROOT/work/main"}
GENOME_DIR=${CTCF_GENOME_DIR:-"$WORK/reference"}
JOBS=${JOBS:-10}
MEME_TIMEOUT=${MEME_TIMEOUT:-3600}
PYTHON=${PYTHON:-python3}
export PYTHONDONTWRITEBYTECODE=1
source "$SCRIPT_DIR/lib/common.sh"
source "$SCRIPT_DIR/lib/cohort.sh"
mode=${1:-}
[[ $mode =~ ^(prepare|smoke|full)$ ]] || die "Usage: $0 prepare|smoke|full"

cohort=calu3-development
SPLIT="$WORK/manifests/$cohort/splits"
PEAKS="$WORK/data/raw/peaks/$cohort.narrowPeak"
PUBLISHED_PLAN="$WORK/extensions/fine-$cohort/plan.json"
COHORT_ROOT="$WORK/sensitivity/calu3-gc010"
PAIRS="$COHORT_ROOT/manifests/negative_pairs"
DATASETS="$COHORT_ROOT/data/processed/datasets"
BACKGROUND="$COHORT_ROOT/data/processed/background"
TRAJECTORIES="$COHORT_ROOT/data/processed/trajectories"
CONFIG="$COHORT_ROOT/config/design.json"
ROBUSTNESS="$COHORT_ROOT/config/robustness.json"
GENOME="$GENOME_DIR/Homo_sapiens.GRCh38.dna.primary_assembly.fa"
SIZES="$GENOME_DIR/GRCh38.chrom.sizes"
BLACKLIST="$ROOT/references/hg38-blacklist.v2.bed"
if [[ $mode == smoke ]]; then RESULTS="$COHORT_ROOT/smoke"; else RESULTS="$COHORT_ROOT/results"; fi
for f in "$SPLIT/ctcf_train_test.tsv" "$PEAKS" "$PUBLISHED_PLAN" "$GENOME" "$SIZES"; do require_nonempty "$f"; done

log "calu3 GC 0.10: configuration"
mkdir -p "$COHORT_ROOT/config"
"$PYTHON" - "$ROOT/config/design.json" "$ROOT/config/robustness.json" "$CONFIG" "$ROBUSTNESS" <<'PY'
import json
import sys
from pathlib import Path
base_design, base_robustness, design_out, robustness_out = sys.argv[1:]
design = json.loads(Path(base_design).read_text())
# As 09_extension_plan.py fine-ctcf: only the levels change.
design["trajectories"] = dict(design["trajectories"], levels_percent=[55.0, 60.0, 65.0, 70.0], samples=10)
robustness = json.loads(Path(base_robustness).read_text())
robustness["negatives"]["cohorts"]["calu3-development"] = {"gc_tolerance": 0.10, "max_rounds": 4000}
for path, text in ((design_out, json.dumps(design, indent=2) + "\n"),
                   (robustness_out, json.dumps(robustness, indent=2) + "\n")):
    path = Path(path)
    if path.exists() and path.read_text() != text:
        raise SystemExit(f"existing configuration differs: {path}")
    path.write_text(text)
PY

prepare_cohort --allow-partial-levels

log "calu3 GC 0.10: checks against the original fine plan"
"$PYTHON" - "$PAIRS/ctcf_negative_pairs.json" "$TRAJECTORIES/plan.json" "$PUBLISHED_PLAN" <<'PY'
import csv
import json
import sys
from pathlib import Path
pairs_path, plan_path, published_path = sys.argv[1:]
pairs = json.loads(Path(pairs_path).read_text())
if pairs.get("gc_tolerance") != 0.10 or pairs["counts"]["train"]["positives"] != pairs["counts"]["train"]["negatives"]:
    raise SystemExit(f"negatives not complete at GC 0.10: {pairs.get('counts')}")
new = json.loads(Path(plan_path).read_text())["tasks"]
old = json.loads(Path(published_path).read_text())["tasks"]
key = lambda t: (t["sample"], t["input_repeat"], float(t["signal_percent"]), t["model"])
new_by, old_by = {key(t): t for t in new}, {key(t): t for t in old}
if len(new) != 160 or set(new_by) != set(old_by):
    raise SystemExit("plan cells differ from the published fine plan")
same = ("sample_seed", "order_seed", "meme_seed", "width", "markov_order", "searchsize", "sample_size", "model")
for k, t in new_by.items():
    o = old_by[k]
    if any(t[f] != o[f] for f in same):
        raise SystemExit(f"seed or parameter differs from the published plan at {k}")
    rows = lambda p: [(r["slot"], r["replacement_rank"], r["positive_id"], r["source"])
                      for r in csv.DictReader(open(p + ".tsv"), delimiter="\t")]
    published_input = Path(published_path).parent / o["trajectory"] / Path(o["input"]).name
    if rows(t["input"]) != rows(str(published_input)):
        raise SystemExit(f"positives or replacement order differ from the published trajectory at {k}")
print(json.dumps({"tasks": len(new), "counts": pairs["counts"], "identical_positives_and_order": True, "check": "ok"}))
PY

discover_and_evaluate "$mode" "$RESULTS" "$ROOT/config/design.json" 55
