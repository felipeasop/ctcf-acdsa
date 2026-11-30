#!/usr/bin/env bash
# Confirmatory CTCF cohorts (protocol fixed 2026-11-21): stages 01-07 of the
# pipeline on the 55-70% grid.
#
#   bash scripts/run_confirmatory_cohort.sh <cohort> prepare   # 01-05, provenance checks, 06 dry-run
#   bash scripts/run_confirmatory_cohort.sh <cohort> smoke     # prepare + 4 real MEME runs + evaluation, separate directory
#   bash scripts/run_confirmatory_cohort.sh <cohort> full      # prepare + all 160 runs + evaluation + summary (resumable)
#
# Cohorts are the rows of manifests/confirmatory_peak_sets.tsv.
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

cohort=${1:-}
mode=${2:-}
[[ $mode =~ ^(prepare|smoke|full)$ ]] || die "Usage: $0 <cohort> prepare|smoke|full"
[[ "$JOBS" =~ ^[1-9][0-9]*$ ]] || die "JOBS must be a positive integer"
SOURCE_MANIFEST="$ROOT/manifests/confirmatory_peak_sets.tsv"
row=$(awk -F'\t' -v c="$cohort" 'NR > 1 && $1 == c' "$SOURCE_MANIFEST")
[[ -n $row && $(printf '%s\n' "$row" | wc -l) -eq 1 ]] || die "Cohort not found once in $SOURCE_MANIFEST: $cohort"

COHORT_ROOT="$WORK/confirmatory/$cohort"
RAW="$COHORT_ROOT/data/raw/peaks"
SPLIT="$COHORT_ROOT/manifests/splits"
PAIRS="$COHORT_ROOT/manifests/negative_pairs"
DATASETS="$COHORT_ROOT/data/processed/datasets"
BACKGROUND="$COHORT_ROOT/data/processed/background"
TRAJECTORIES="$COHORT_ROOT/data/processed/trajectories"
CONFIG="$COHORT_ROOT/config/design.json"
ROBUSTNESS="$COHORT_ROOT/config/robustness.json"
MANIFEST="$COHORT_ROOT/config/input.tsv"
BLACKLIST="$ROOT/references/hg38-blacklist.v2.bed"
GENOME="$GENOME_DIR/Homo_sapiens.GRCh38.dna.primary_assembly.fa"
SIZES="$GENOME_DIR/GRCh38.chrom.sizes"
PEAKS="$RAW/$cohort.narrowPeak"
if [[ $mode == smoke ]]; then RESULTS="$COHORT_ROOT/smoke"; else RESULTS="$COHORT_ROOT/results"; fi

log "$cohort: configuration (CTCF, GC 0.10, levels 70/65/60/55)"
mkdir -p "$COHORT_ROOT/config"
"$PYTHON" - "$ROOT/config/design.json" "$ROOT/config/robustness.json" "$CONFIG" "$ROBUSTNESS" "$MANIFEST" "$cohort" "$row" <<'PY'
import json
import sys
from pathlib import Path
base_design, base_robustness, design_out, robustness_out, manifest, cohort, row = sys.argv[1:]
design = json.loads(Path(base_design).read_text())
design.update({"status": "confirmatory_frozen_protocol_2026-11-21", "development_cohort": cohort,
               "validation_cohorts": [cohort], "cohort_factors": {cohort: "CTCF"}})
design["factors"] = {"CTCF": design["factors"]["CTCF"]}
design["trajectories"]["levels_percent"] = [70, 65, 60, 55]
robustness = json.loads(Path(base_robustness).read_text())
# GC tolerance 0.10 and the search budget of the A549/MCF-7 cohorts.
robustness["negatives"]["cohorts"] = {cohort: {"gc_tolerance": 0.10, "max_rounds": 4000}}
header = "cohort\texperiment\tbiosample\tbiological_replicates\tpeak_accession\tpeak_type\tmd5\turl\n"
for path, text in ((design_out, json.dumps(design, indent=2) + "\n"),
                   (robustness_out, json.dumps(robustness, indent=2) + "\n"),
                   (manifest, header + row + "\n")):
    path = Path(path)
    if path.exists() and path.read_text() != text:
        raise SystemExit(f"existing configuration differs from the protocol: {path}")
    path.write_text(text)
PY

log "$cohort: stage 01"
bash "$SCRIPT_DIR/01_download_inputs.sh" "$MANIFEST" "$RAW" "$GENOME_DIR"
prepare_cohort --allow-partial-levels

log "$cohort: provenance and plan checks"
"$PYTHON" - "$PAIRS/ctcf_negative_pairs.json" "$BACKGROUND/summary.json" "$TRAJECTORIES/plan.json" \
    "$CONFIG" "$DATASETS" "$cohort" <<'PY'
import json
import sys
from pathlib import Path
pairs_path, background_path, plan_path, design_path, datasets, cohort = sys.argv[1:]
pairs = json.loads(Path(pairs_path).read_text())
background = json.loads(Path(background_path).read_text())
plan = json.loads(Path(plan_path).read_text())
design = json.loads(Path(design_path).read_text())
if pairs.get("gc_tolerance") != 0.10 or pairs.get("maximum_rounds") != 4000:
    raise SystemExit(f"negative pairs do not follow the protocol: {pairs_path}")
if background["source"] != str((Path(datasets) / "train_negatives.fa").resolve()):
    raise SystemExit(f"background source differs from the cohort training negatives: {background_path}")
if plan.get("config") != design:
    raise SystemExit("trajectory plan differs from the cohort design")
tasks = plan["tasks"]
cells = {(t["sample"], t["input_repeat"], t["signal_percent"], t["model"]) for t in tasks}
expected = {(s, r, float(level), m) for s in range(1, 11) for r in (0, 1)
            for level in (70, 65, 60, 55) for m in ("oops", "zoops")}
if len(tasks) != 160 or cells != expected or {t["cohort"] for t in tasks} != {cohort}:
    raise SystemExit(f"plan must contain the 160 planned cells; found {len(tasks)}")
if {(t["width"], t["markov_order"], t["searchsize"], t["sample_size"]) for t in tasks} != {(19, 2, 0, 1000)}:
    raise SystemExit("discovery parameters differ from the published CTCF settings")
for task in tasks:
    if not Path(task["input"]).is_file() or not Path(task["input"] + ".tsv").is_file():
        raise SystemExit(f"trajectory input is missing: {task['input']}")
print(json.dumps({"cohort": cohort, "tasks": len(tasks), "check": "ok"}))
PY

discover_and_evaluate "$mode" "$RESULTS" "$CONFIG" 55
