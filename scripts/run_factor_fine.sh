#!/usr/bin/env bash
# Fine grid of a factor. Levels come from results/revision_fine_windows.json; datasets, pairs,
# background, seeds and replacement order are those of the broad grid (checked below).
#
#   bash scripts/run_factor_fine.sh <cohort> prepare|smoke|full
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ROOT=$(cd "$SCRIPT_DIR/.." && pwd)
WORK=${WORK:-"$ROOT/work/main"}
JOBS=${JOBS:-10}
MEME_TIMEOUT=${MEME_TIMEOUT:-3600}
PYTHON=${PYTHON:-python3}
export PYTHONDONTWRITEBYTECODE=1
source "$SCRIPT_DIR/lib/common.sh"
source "$SCRIPT_DIR/lib/cohort.sh"
cohort=${1:-}
mode=${2:-}
[[ $mode =~ ^(prepare|smoke|full)$ ]] || die "Usage: $0 <cohort> prepare|smoke|full"
row=$(awk -F'\t' -v c="$cohort" 'NR > 1 && $1 == c' "$ROOT/manifests/factor_peak_sets.tsv")
[[ -n $row ]] || die "Cohort not in the factor manifest: $cohort"
reference_file=$(cut -f10 <<<"$row")

BASE="$WORK/night/$cohort"
DATASETS="$BASE/data/processed/$cohort/datasets"
BACKGROUND="$BASE/data/processed/$cohort/background"
BROAD_PLAN="$BASE/data/processed/$cohort/trajectories/plan.json"
PAIRS="$BASE/manifests/negative_pairs"
BASE_CONFIG="$BASE/config/design.json"
FINE="$BASE/fine"
CONFIG="$FINE/config/design.json"
TRAJECTORIES="$FINE/trajectories"
if [[ $mode == smoke ]]; then RESULTS="$FINE/smoke"; else RESULTS="$FINE/results"; fi
for f in "$BACKGROUND/train_negatives_markov2.txt" "$BROAD_PLAN" "$PAIRS/ctcf_negative_pairs.tsv" "$BASE_CONFIG" "$ROOT/results/revision_fine_windows.json"; do require_nonempty "$f"; done

log "$cohort fine: configuration"
mkdir -p "$FINE/config"
"$PYTHON" - "$ROOT/results/revision_fine_windows.json" "$BASE_CONFIG" "$CONFIG" "$cohort" <<'PY'
import json
import sys
from pathlib import Path
windows, base, out, cohort = sys.argv[1:]
entry = json.loads(Path(windows).read_text())["factors"][cohort]
if not entry.get("eligible"):
    raise SystemExit(f"{cohort} is not eligible for a fine grid")
design = json.loads(Path(base).read_text())
design["status"] = "exploratory_fine_grid_revision"
design["trajectories"] = dict(design["trajectories"], levels_percent=entry["window"]["levels"], samples=10)
text = json.dumps(design, indent=2) + "\n"
out = Path(out)
if out.exists() and out.read_text() != text:
    raise SystemExit(f"existing configuration differs: {out}")
out.write_text(text)
PY
if [[ ! -s "$TRAJECTORIES/plan.json" ]]; then
    rm -rf "$TRAJECTORIES"
    "$PYTHON" "$SCRIPT_DIR/05_trajectories.py" --cohort "$cohort" --datasets "$DATASETS" --pairs "$PAIRS/ctcf_negative_pairs.tsv" \
        --config "$CONFIG" --output "$TRAJECTORIES" --allow-partial-levels
fi

log "$cohort fine: checks against the broad plan"
"$PYTHON" - "$TRAJECTORIES/plan.json" "$BROAD_PLAN" "$CONFIG" <<'PY'
import csv
import json
import sys
from pathlib import Path
fine_path, broad_path, config_path = sys.argv[1:]
fine_plan = json.loads(Path(fine_path).read_text())
if fine_plan["config"] != json.loads(Path(config_path).read_text()):
    raise SystemExit("fine plan differs from its configuration")
fine, broad = fine_plan["tasks"], json.loads(Path(broad_path).read_text())["tasks"]
levels = fine_plan["config"]["trajectories"]["levels_percent"]
cells = {(t["sample"], t["input_repeat"], float(t["signal_percent"]), t["model"]) for t in fine}
expected = {(s, r, float(l), m) for s in range(1, 11) for r in (0, 1) for l in levels for m in ("oops", "zoops")}
if len(fine) != 160 or cells != expected:
    raise SystemExit(f"fine plan must contain the 160 expected cells; found {len(fine)}")
reference = {(t["sample"], t["input_repeat"], t["model"]): t for t in broad if float(t["signal_percent"]) == 100}
fields = ("sample_seed", "order_seed", "meme_seed", "width", "markov_order", "searchsize", "sample_size", "threads", "trajectory")
rows = lambda p: [(r["slot"], r["replacement_rank"], r["positive_id"], r["negative_id"])
                  for r in csv.DictReader(open(p + ".tsv"), delimiter="\t")]
cache = {}
for t in fine:
    b = reference[t["sample"], t["input_repeat"], t["model"]]
    if any(t[f] != b[f] for f in fields):
        raise SystemExit(f"seed or parameter differs from the broad plan: {t['trajectory']}")
    if t["input"] not in cache:
        cache[t["input"]] = rows(t["input"]) == rows(b["input"])
    if not cache[t["input"]]:
        raise SystemExit(f"positives, controls or replacement order differ: {t['input']}")
print(json.dumps({"tasks": len(fine), "levels": levels, "identical_trajectories_to_broad": True, "check": "ok"}))
PY

smoke_level=$("$PYTHON" -c 'import json,sys; print(f"{json.load(open(sys.argv[1]))["config"]["trajectories"]["levels_percent"][-1]:g}")' "$TRAJECTORIES/plan.json")
discover_and_evaluate "$mode" "$RESULTS" "$BASE_CONFIG" "$smoke_level" --reference "$ROOT/references/$reference_file"
