# OOPS-ZOOPS disagreement and motif quality

Code and compact results for "When Does Disagreement Between Motif Models Reflect Poor Predictions?" (ACDSA 2027). MEME is run with the OOPS and ZOOPS occurrence models on ENCODE GRCh38 peak sets while peak sequences are progressively replaced by GC-matched genomic controls. The question is whether the distance between the two motifs tracks the loss of held-out average precision (AP).

Cohorts:

| Role | Factor and cell line | Grid |
|---|---|---|
| Development | CTCF, Calu-3 | 100–0% and 55–70% |
| External | CTCF, A549 and MCF-7; GABPA, A549 | 100–0% and 55–70% (CTCF); widths 10–14 (GABPA) |
| Confirmatory | CTCF, K562 and GM12878 | 55–70% |
| Exploratory | REST, ETS1, CEBPB, USF1 and NR3C1, A549 | 100–0%; fine grid for CEBPB and USF1 |

## Environments

`environment.yml` and its exact lock `conda-linux-64.lock` provide MEME 5.5.9, Python, NumPy and scikit-learn for everything except the figure. `17_figure1.py` uses the separate matplotlib environment in `environment-figures.yml` / `conda-figures-linux-64.lock`.

## Reproducing the numbers without MEME

The tables in `results/` are enough to recompute every statistic in the paper. Bootstrap seeds are fixed, so on the locked environment the outputs match the versioned files byte for byte:

```bash
bash scripts/reanalyze_results.sh      # rewrites final_analysis.json and the provenance manifest

out=$(mktemp -d)
python3 scripts/14_revision_analysis.py --output "$out/revision_analysis.json"
python3 scripts/13_confirmatory_analysis.py --pairs-input results/confirmatory_pairs.tsv \
    --output "$out/confirmatory_analysis.json" --pairs-output "$out/confirmatory_pairs.tsv"
cmp "$out/revision_analysis.json" results/revision_analysis.json
cmp "$out/confirmatory_analysis.json" results/confirmatory_analysis.json

python3 scripts/18_render_revision_values.py --output "$out/revision_values.tex"   # LaTeX macros used in the paper
python3 scripts/17_figure1.py --output "$out/figure1.pdf"                          # figure environment
```

Scripts 13, 14 and 16 refuse to overwrite an existing result, so they need `--output` when the file is already in `results/`. The provenance manifest records the commit and the machine, so it differs between runs.

## Running the pipeline

The main pipeline (stages 00–08) downloads GRCh38 and the peak sets in `manifests/external_peak_sets.tsv`, checks their MD5, and runs the four original cohorts:

```bash
bash scripts/run_pipeline.sh --check-only   # dependencies, syntax and tests
bash scripts/run_pipeline.sh --jobs 10
JOBS=10 bash scripts/run_extensions.sh      # CTCF 55–70%, GABPA widths, then stages 11–12
```

Each MEME run uses one core, so `--jobs` is the number of runs in parallel. Runtime data go to `work/main/` (ignored by Git); a completed run is reused only after its plan, seed and inputs are checked, and an incomplete directory stops the pipeline instead of being mixed with a new one. On a 12-thread laptop, 240 MEME runs took about 5.5 hours with 10 jobs.

The cohorts added in the revision have their own runners. Each takes a mode: `prepare` runs stages 01–05, checks the configuration and plan, and lists the MEME tasks without running them; `smoke` runs one trajectory at one level in a separate directory; `full` runs everything and can be restarted.

```bash
export CTCF_GENOME_DIR=/path/to/GRCh38        # Homo_sapiens.GRCh38.dna.primary_assembly.fa and GRCh38.chrom.sizes
bash scripts/run_confirmatory_cohort.sh ctcf-k562-encsr000ako full   # rows of manifests/confirmatory_peak_sets.tsv
bash scripts/run_factor_cohort.sh cebpb-a549-encsr000bub full        # rows of manifests/factor_peak_sets.tsv
bash scripts/run_factor_fine.sh cebpb-a549-encsr000bub full          # levels from results/revision_fine_windows.json
bash scripts/run_calu3_gc_sensitivity.sh full                        # Calu-3 55–70% with GC tolerance 0.10
python3 scripts/20_streme_benchmark.py --jobs 10                     # STREME on every primary input
```

## Scripts

| Stage | Script | Output |
|---:|---|---|
| 00 | `00_preflight.sh` | checks tools, syntax and tests |
| 01 | `01_download_inputs.sh` | genome and peak files, MD5-checked |
| 02 | `02_prepare_splits.py` | 201-nt windows and grouped train/test split |
| 03 | `03_generate_negatives.py` | GC-matched controls and FASTA files |
| 04 | `04_prepare_background.py` | order-2 Markov background from training controls |
| 05 | `05_trajectories.py` | trajectories, seeds and the MEME plan |
| 06 | `06_discover.py` | MEME OOPS and ZOOPS runs |
| 07 | `07_evaluate.py` | held-out AP/AUROC and TOMTOM comparison |
| 08 | `08_reliability.py` | logistic diagnostic of the first submission |
| 09 | `09_extension_plan.py` | plans for the CTCF fine grid and GABPA widths |
| 10 | `10_summarize_extension.py` | per-run summary of an evaluation |
| 11 | `11_final_analysis.py` | `final_analysis.json`, `final_analysis_pairs.tsv`, `gabpa_diagnostics.json` |
| 12 | `12_record_provenance.py` | `reproducibility_manifest.json` (versions and SHA-256 of inputs, code and results) |
| 13 | `13_confirmatory_analysis.py` | `confirmatory_analysis.json`, `confirmatory_pairs.tsv` |
| 14 | `14_revision_analysis.py` | `revision_analysis.json` |
| 15 | `15_extra_cohorts_analysis.py` | `revision_extra_cohorts.json`, `revision_extra_pairs.tsv` |
| 16 | `16_overlap_sensitivity.py` | `revision_overlap_sensitivity.json` |
| 17 | `17_figure1.py` | Figure 1 |
| 18 | `18_render_revision_values.py` | LaTeX macros for the numbers added in the revision |
| 19 | `19_select_fine_windows.py` | `revision_fine_windows.json` |
| 20 | `20_streme_benchmark.py` | `revision_streme.json`, `revision_streme_runs.tsv` |
| 21 | `21_cohort_counts.py` | `revision_cohort_counts.json` (Table I) |
| 22 | `22_encode_catalog_count.py` | `revision_encode_catalog.json` (queries the ENCODE portal; a new run reflects the portal on that day) |

Scripts 15, 16, 19, 20 and 21 read MEME and TOMTOM outputs from `work/main/`, so they need the full pipeline; script 13 does too unless it is given `--pairs-input`. `meme_xml_to_html` and `tomtom_xml_to_html` let a relocated MEME installation find its Perl scripts.

`19_select_fine_windows.py` applies the fine-grid rule to every factor with a broad grid, so NR3C1 also gets a window (80–95%). Its fine grid was not run: the extension protocol limited NR3C1 to the broad grid.

## Parameters

All values are read from `config/design.json` and `config/robustness.json`; the table only summarizes them. Both files are kept exactly as they were when the runs were made, and their SHA-256 hashes are in the provenance manifest. Some keys are left over from earlier versions of the pipeline and are no longer read: in `robustness.json`, the `trajectories` block, the `meme` keys other than `markov_order`, and the `analysis` block; in `design.json`, `refinement`. The `status` field of `design.json` is only a label copied into each plan. The trajectory and MEME seeds come from `design.json`.

| Stage | Parameter | Value |
|---|---|---|
| 02 | Window around the summit | 201 nt |
| 02 | Test fraction; score bins; seed | 0.2; 5 (narrowPeak column 9); 20260826 |
| 03 | GC tolerance | 0.05 for Calu-3 (first submission), 0.10 for every other cohort |
| 03 | Controls per peak (train; test); seed | 1; 10; 20260827 |
| 04 | Markov order (training controls only) | 2 |
| 05 | Trajectories; sequences each; inputs per level | 10; 1,000; 2 (primary and resampled) |
| 05 | Sample, order and MEME seeds | 20260915, 20260916, 20260917, with per-trajectory streams derived by SHA-256 |
| 06 | MEME 5.5.9 | `-dna -revcomp -mod oops\|zoops -nmotifs 1 -w <width> -searchsize 0 -markov_order 2 -bfile <background> -seed <seed>` |
| 06 | Width | CTCF 19; GABPA 10 (10–14 in the width extension); the other factors in `manifests/factor_peak_sets.tsv` |
| 07 | Score; metrics | maximum log-odds over both strands, pseudocount 0.5; AP (primary) and AUROC |
| 07 | Reference match | TOMTOM `-dist pearson`, p ≤ 0.05 with the factor's minimum overlap |
| 11 | Motif distance | column JSD (base 2) over an alignment covering ≥ 80% of the longer motif, unmatched columns at maximum distance; TV and Hellinger as sensitivity |
| 11 | Model | outcome 1 − AP, centred within cohort × signal × width; controls: MEME confidence log(1 + max(0, −log10 E)), resampling change, and the ZOOPS site fraction |
| 11 | Uncertainty | 10,000 bootstrap resamples of whole trajectories, percentile intervals, seed 20260925 |

## Scope

The benchmark measures how well each motif recovers a fixed reference and separates held-out peaks from matched genomic controls as the input is contaminated. The compact results reproduce the reported statistics; the downloads and MEME output directories come only from the full pipeline.
