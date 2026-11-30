#!/usr/bin/env bash
# Additional A549 factors on the 100-0% grid (rows of manifests/factor_peak_sets.tsv):
# GC tolerance 0.10, 8000 search rounds, the factor's JASPAR reference and width.
#
#   bash scripts/run_factor_cohort.sh <cohort> prepare   # 01-05, checks, 06 dry-run
#   bash scripts/run_factor_cohort.sh <cohort> smoke     # + 4 real MEME runs (trajectory 1, smoke level) + evaluation
#   bash scripts/run_factor_cohort.sh <cohort> full      # + all 240 runs + evaluation + summary (resumable)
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
SOURCE_MANIFEST="$ROOT/manifests/factor_peak_sets.tsv"
row=$(awk -F'\t' -v c="$cohort" 'NR > 1 && $1 == c' "$SOURCE_MANIFEST")
[[ -n $row && $(printf '%s\n' "$row" | wc -l) -eq 1 ]] || die "Cohort not found once in $SOURCE_MANIFEST: $cohort"
IFS=$'\t' read -r _ experiment biosample replicates accession peak_type md5 url factor reference_file width minimum_overlap smoke_level <<<"$row"
[[ -s "$ROOT/references/$reference_file" ]] || die "Missing reference motif: $reference_file"

COHORT_ROOT="$WORK/night/$cohort"
RAW="$COHORT_ROOT/data/raw/peaks"
SPLIT="$COHORT_ROOT/manifests/splits"
PAIRS="$COHORT_ROOT/manifests/negative_pairs"
DATASETS="$COHORT_ROOT/data/processed/$cohort/datasets"
BACKGROUND="$COHORT_ROOT/data/processed/$cohort/background"
TRAJECTORIES="$COHORT_ROOT/data/processed/$cohort/trajectories"
CONFIG="$COHORT_ROOT/config/design.json"
ROBUSTNESS="$COHORT_ROOT/config/robustness.json"
MANIFEST="$COHORT_ROOT/config/input.tsv"
BLACKLIST="$ROOT/references/hg38-blacklist.v2.bed"
GENOME="$GENOME_DIR/Homo_sapiens.GRCh38.dna.primary_assembly.fa"
SIZES="$GENOME_DIR/GRCh38.chrom.sizes"
PEAKS="$RAW/$cohort.narrowPeak"
if [[ $mode == smoke ]]; then RESULTS="$COHORT_ROOT/smoke"; else RESULTS="$COHORT_ROOT/results/$cohort"; fi

log "$cohort: configuration ($factor, width $width, reference $reference_file)"
mkdir -p "$COHORT_ROOT/config"
"$PYTHON" - "$ROOT/config/design.json" "$ROOT/config/robustness.json" "$CONFIG" "$ROBUSTNESS" "$MANIFEST" \
    "$cohort" "$factor" "$reference_file" "$width" "$minimum_overlap" "$experiment" "$biosample" "$replicates" \
    "$accession" "$peak_type" "$md5" "$url" <<'PY'
import json
import sys
from pathlib import Path
(base_design, base_robustness, design_out, robustness_out, manifest, cohort, factor, reference, width, overlap,
 experiment, biosample, replicates, accession, peak_type, md5, url) = sys.argv[1:]
design = json.loads(Path(base_design).read_text())
design.update({"status": "exploratory_new_factor_cohort", "development_cohort": cohort,
    "validation_cohorts": [cohort], "cohort_factors": {cohort: factor},
    "factors": {factor: {"width": int(width), "reference_id": reference.rsplit('.', 1)[0],
                          "reference_file": reference, "reference_minimum_overlap": int(overlap)}}})
robustness = json.loads(Path(base_robustness).read_text())
robustness["negatives"]["cohorts"][cohort] = {"gc_tolerance": 0.10, "max_rounds": 8000}
header = "\t".join(("cohort", "experiment", "biosample", "biological_replicates", "peak_accession", "peak_type", "md5", "url")) + "\n"
texts = {design_out: json.dumps(design, indent=2) + "\n", robustness_out: json.dumps(robustness, indent=2) + "\n",
         manifest: header + "\t".join((cohort, experiment, biosample, replicates, accession, peak_type, md5, url)) + "\n"}
for path, text in texts.items():
    path = Path(path)
    if path.exists() and path.read_text() != text:
        raise SystemExit(f"existing configuration differs from the manifest-derived one: {path}")
    path.write_text(text)
PY

log "$cohort: stage 01"
bash "$SCRIPT_DIR/01_download_inputs.sh" "$MANIFEST" "$RAW" "$GENOME_DIR"
# shellcheck disable=SC2119  # no extra options for stage 05
prepare_cohort

log "$cohort: provenance and plan checks"
"$PYTHON" - "$PAIRS/ctcf_negative_pairs.json" "$TRAJECTORIES/plan.json" "$CONFIG" "$cohort" "$width" <<'PY'
import json
import sys
from pathlib import Path
pairs_path, plan_path, design_path, cohort, width = sys.argv[1:]
pairs = json.loads(Path(pairs_path).read_text())
plan = json.loads(Path(plan_path).read_text())
if pairs.get("gc_tolerance") != 0.10 or pairs.get("maximum_rounds") != 8000:
    raise SystemExit("negative pairs differ from the factor settings (GC 0.10, 8000 rounds)")
if pairs["counts"]["train"]["positives"] != pairs["counts"]["train"]["negatives"]:
    raise SystemExit(f"incomplete training negatives: {pairs['counts']}")
if plan.get("config") != json.loads(Path(design_path).read_text()):
    raise SystemExit("trajectory plan differs from the cohort design")
tasks = plan["tasks"]
cells = {(t["sample"], t["input_repeat"], float(t["signal_percent"]), t["model"]) for t in tasks}
expected = {(s, r, float(l), m) for s in range(1, 11) for r in (0, 1) for l in (100, 75, 50, 25, 10, 0) for m in ("oops", "zoops")}
if len(tasks) != 240 or cells != expected or {t["cohort"] for t in tasks} != {cohort}:
    raise SystemExit(f"plan must contain exactly 240 cells; found {len(tasks)}")
if {t["width"] for t in tasks} != {int(width)}:
    raise SystemExit("motif width differs from the manifest")
print(json.dumps({"cohort": cohort, "tasks": len(tasks), "counts": pairs["counts"], "check": "ok"}))
PY

discover_and_evaluate "$mode" "$RESULTS" "$CONFIG" "$smoke_level" --reference "$ROOT/references/$reference_file"
