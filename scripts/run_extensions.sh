#!/usr/bin/env bash
# Exploratory extensions (CTCF fine grid, GABPA widths), final analysis and provenance.
# Completed plans, discoveries and evaluations are reused.
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ROOT=$(cd "$SCRIPT_DIR/.." && pwd)
WORK=${WORK:-"$ROOT/work/main"}
JOBS=${JOBS:-1}
MEME_TIMEOUT=${MEME_TIMEOUT:-3600}
PYTHON=${PYTHON:-python3}
export PYTHONDONTWRITEBYTECODE=1

[[ "$JOBS" =~ ^[1-9][0-9]*$ ]] || { printf 'JOBS must be a positive integer.\n' >&2; exit 2; }

# Stages 06, 07 and the summary for one extension plan, reusing completed steps.
run_plan() {
    local cohort=$1 plan=$2 out=$3
    local processed="$WORK/data/processed/$cohort"
    mkdir -p "$out/discoveries"
    "$PYTHON" "$SCRIPT_DIR/06_discover.py" --plan "$plan" \
        --background "$processed/background/train_negatives_markov2.txt" \
        --jobs "$JOBS" --timeout "$MEME_TIMEOUT" --output "$out/discoveries" --execute
    if [[ ! -s "$out/evaluation/metrics.tsv" ]]; then
        "$PYTHON" "$SCRIPT_DIR/07_evaluate.py" --discoveries "$out/discoveries" \
            --positives "$processed/datasets/test_positives.fa" \
            --negatives "$processed/datasets/test_negatives.fa" \
            --background "$processed/background/train_negatives_markov2.txt" \
            --config "$ROOT/config/design.json" --order 2 --pseudocount 0.5 \
            --output "$out/evaluation"
    fi
    if [[ ! -s "$out/summary.json" ]]; then
        "$PYTHON" "$SCRIPT_DIR/10_summarize_extension.py" \
            --evaluation "$out/evaluation" --output "$out/summary.json"
    fi
}

bash "$SCRIPT_DIR/00_preflight.sh"
for cohort in calu3-development a549-encsr035oxa mcf7-encsr000ahd; do
    if [[ ! -s "$WORK/extensions/fine-$cohort/plan.json" ]]; then
        "$PYTHON" "$SCRIPT_DIR/09_extension_plan.py" --mode fine-ctcf \
            --cohort "$cohort" --work "$WORK" --levels 55 60 65 70 --samples 10 \
            --output "$WORK/extensions/fine-$cohort"
    fi
    run_plan "$cohort" "$WORK/extensions/fine-$cohort/plan.json" "$WORK/results/extensions/fine-$cohort"
done

GABPA=gabpa-a549-encsr000bpy
if [[ ! -s "$WORK/extensions/gabpa-width/plan.json" ]]; then
    "$PYTHON" "$SCRIPT_DIR/09_extension_plan.py" --mode gabpa-width \
        --cohort "$GABPA" --work "$WORK" --levels 50 75 100 \
        --samples 10 --widths 10 11 12 13 14 \
        --source-plan "$WORK/data/processed/$GABPA/trajectories/plan.json" \
        --output "$WORK/extensions/gabpa-width"
fi
run_plan "$GABPA" "$WORK/extensions/gabpa-width/plan.json" "$WORK/results/extensions/gabpa-width"

"$PYTHON" "$SCRIPT_DIR/11_final_analysis.py" --work "$WORK" \
    --output "$ROOT/results/final_analysis.json" \
    --pairs-output "$ROOT/results/final_analysis_pairs.tsv" \
    --gabpa-diagnostics "$ROOT/results/gabpa_diagnostics.json"
"$PYTHON" "$SCRIPT_DIR/12_record_provenance.py" \
    --analysis "$ROOT/results/final_analysis.json" \
    --output "$ROOT/results/reproducibility_manifest.json"
printf 'Extensions, final analysis, and provenance completed.\n'
