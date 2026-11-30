#!/usr/bin/env bash
# Stages shared by the cohort runners. The caller sets the paths (SPLIT, PAIRS,
# DATASETS, BACKGROUND, TRAJECTORIES, CONFIG, ROBUSTNESS, PEAKS, GENOME, SIZES,
# BLACKLIST), cohort, PYTHON and SCRIPT_DIR. Completed stages are skipped.
# shellcheck disable=SC2153,SC2154

# Stages 02-05. Extra arguments go to 05_trajectories.py.
prepare_cohort() {
    if [[ ! -s $SPLIT/ctcf_train_test.tsv ]]; then
        log "$cohort: stage 02"
        "$PYTHON" "$SCRIPT_DIR/02_prepare_splits.py" --narrowpeak "$PEAKS" --chrom-sizes "$SIZES" \
            --blacklist "$BLACKLIST" --config "$ROBUSTNESS" --output-dir "$SPLIT"
    fi
    if [[ ! -s $PAIRS/ctcf_negative_pairs.json ]]; then
        log "$cohort: stage 03"
        "$PYTHON" "$SCRIPT_DIR/03_generate_negatives.py" --cohort "$cohort" --split "$SPLIT/ctcf_train_test.tsv" \
            --genome "$GENOME" --chrom-sizes "$SIZES" --peaks "$PEAKS" --blacklist "$BLACKLIST" \
            --config "$ROBUSTNESS" --output-dir "$PAIRS" --fasta-dir "$DATASETS"
    fi
    if [[ ! -s $BACKGROUND/summary.json ]]; then
        log "$cohort: stage 04"
        mkdir -p "$BACKGROUND"
        "$PYTHON" "$SCRIPT_DIR/04_prepare_background.py" --train-negatives "$DATASETS/train_negatives.fa" \
            --test-negatives "$DATASETS/test_negatives.fa" --config "$ROBUSTNESS" \
            --output "$BACKGROUND/train_negatives_markov2.txt" --uniform-output "$BACKGROUND/uniform_order0.txt" \
            --summary "$BACKGROUND/summary.json"
    fi
    if [[ ! -s $TRAJECTORIES/plan.json ]]; then
        log "$cohort: stage 05"
        "$PYTHON" "$SCRIPT_DIR/05_trajectories.py" --cohort "$cohort" --datasets "$DATASETS" \
            --pairs "$PAIRS/ctcf_negative_pairs.tsv" --config "$CONFIG" --output "$TRAJECTORIES" "$@"
    fi
}

# Stages 06, 07 and the summary.
#   discover_and_evaluate MODE RESULTS EVALUATION_CONFIG SMOKE_LEVEL [07_evaluate.py arguments]
# prepare: dry-run of 06 only. smoke: trajectory 1 at SMOKE_LEVEL. full: the whole plan.
discover_and_evaluate() {
    local mode=$1 results=$2 evaluation_config=$3 smoke_level=$4
    shift 4
    local background=$BACKGROUND/train_negatives_markov2.txt
    local discover=("$PYTHON" "$SCRIPT_DIR/06_discover.py" --plan "$TRAJECTORIES/plan.json" --background "$background"
                    --jobs "$JOBS" --timeout "$MEME_TIMEOUT" --output "$results/discoveries")
    if [[ $mode == prepare ]]; then
        log "$cohort: stage 06 dry-run (nothing executed)"
        "${discover[@]}"
        return
    fi
    [[ $mode == smoke ]] && discover+=(--samples 1 --levels "$smoke_level")
    mkdir -p "$results/discoveries"
    log "$cohort: stage 06 ($mode, JOBS=$JOBS)"
    "${discover[@]}" --execute
    log "$cohort: stage 07"
    "$PYTHON" "$SCRIPT_DIR/07_evaluate.py" --discoveries "$results/discoveries" \
        --positives "$DATASETS/test_positives.fa" --negatives "$DATASETS/test_negatives.fa" \
        --background "$background" --config "$evaluation_config" --order 2 --pseudocount 0.5 \
        --output "$results/evaluation" "$@"
    "$PYTHON" "$SCRIPT_DIR/10_summarize_extension.py" --evaluation "$results/evaluation" --output "$results/summary.json"
    log "$cohort: $mode completed: $results/summary.json"
}
