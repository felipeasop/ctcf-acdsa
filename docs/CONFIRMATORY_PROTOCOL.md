# Confirmatory protocol: CTCF in two new cell lines

Fixed on 21 November 2026 by the first author, before any K562 or GM12878 data were downloaded.

In the first analysis, OOPS–ZOOPS disagreement was associated with AP loss in the 55–70% range of the three original CTCF cohorts, but that range was chosen after the broad grid had been seen. This protocol tests the same association on new data, with the data, analysis and decision rule set before the data exist.

## Hypotheses and decision rule

H1 (OOPS) and H2 (ZOOPS): within cohort × signal groups, the partial correlation between JSD disagreement and AP loss, adjusted for the controls listed under Analysis, is positive. A hypothesis is confirmed if the 95% interval of the estimate pooled over the new cohorts has a lower bound above zero, and is not confirmed otherwise. The paper reports either outcome.

Three secondary results are descriptive and support no confirmation claim: the partial correlation in each cohort, the leave-one-trajectory-out ΔR², and the ΔRMSE when the relationship fitted on the three original cohorts is applied, without refitting, to each new cohort.

## Data

CTCF ChIP-seq from ENCODE (human, GRCh38, preferred-default IDR thresholded peaks) in the Tier 1 lines K562 and GM12878. Neither was used before, and they were chosen for their ENCODE tier alone. If a line has several qualifying experiments, the one with the lowest ENCSR accession is taken. Its experiment, file and MD5 are written to the manifest before stage 02. A line without a qualifying file is replaced by HepG2 under the same rule, recorded as a deviation.

## Processing

Stages 01–07 of the published pipeline run unchanged: MEME 5.5.9 with `-revcomp -nmotifs 1 -w 19 -searchsize 0 -markov_order 2`, OOPS and ZOOPS, and an order-2 background built from training controls only. The GC tolerance is 0.10, the value of every external cohort; the Calu-3 value of 0.05 is not reused. Only the 55, 60, 65 and 70% levels are run, with 10 trajectories of 1,000 peak–control pairs and a primary and a resampled input at each level, using the seeds in `config/design.json`. This gives 160 MEME runs per cohort. Held-out evaluation uses 10 matched controls per test peak; the outcome is 1 − AP, and the `CTCF_full` reference serves only for interpretation.

## Analysis

The model is `conditional_statistic` from `scripts/11_final_analysis.py`: values are centred within cohort × signal groups, with MEME confidence and resampling change as controls and, for ZOOPS, the site fraction as well. The interval is the percentile interval of 10,000 resamples of whole trajectories (20 trajectories pooled, seed 20260925). The analysis code was written and tested before the data existed. Results go to `results/confirmatory_analysis.json` and `results/confirmatory_pairs.tsv`, and no earlier result file is overwritten.

## Reporting

The paper labels these results confirmatory and keeps them apart from the exploratory ones, whatever their direction. The other extensions (the fine grid on the original cohorts, the GABPA widths, and the added factors) remain exploratory.

## Deviations

1. **21 November, peak file (before any download).** The lowest-accession experiments are K562 ENCSR000AKO and GM12878 ENCSR000AKB. Each has two preferred-default GRCh38 peak files, and the data rule did not say which one to use. The first author chose the optimal IDR thresholded peaks in both, since this type exists in both experiments and was used for MCF-7 and GABPA: K562 ENCFF519CXF (MD5 7828af6ccfcb579226ce54757b98f05b) and GM12878 ENCFF356LIU (MD5 bec0a5b3954eadf15bf0e901b863b037). Source: ENCODE REST API, queried 21 November 2026.
2. **21 November, GM12878 experiment (before any MEME run in this cohort).** Both peak files of ENCSR000AKB (ENCFF356LIU and ENCFF797SDL) contain negative values in narrowPeak column 9 (−log10 q-value), in 492 and 494 peaks, and stage 02 rejects such files by design. The rule was made explicit: take the lowest ENCSR whose preferred-default GRCh38 peak file passes the validation of the unchanged pipeline. GM12878 therefore uses ENCSR000DKV with ENCFF827JRI (IDR thresholded peaks, 3 biological replicates, its only preferred-default file, no negative q-values; MD5 a63064a7119b92f71eaef6bf7d3761fb). K562 keeps ENCFF519CXF. No outcome had been seen in either cohort.
3. **21 November, smoke test.** Before the unattended runs, 4 MEME tasks of K562 (trajectory 1, 55%, both inputs, OOPS and ZOOPS) and their evaluation ran in a separate directory to test the pipeline. Their AP values and one disagreement value were seen during that check. Nothing changed afterwards, because the protocol, code, data and decision rule were already fixed. The analysis does not use the smoke outputs; the full run recomputes those cells from scratch with the same seeds.
4. **29 November, text and file locations.** This text was edited for readability; the hypotheses, data, processing, analysis and decision rule are unchanged. The manifest is now `manifests/confirmatory_peak_sets.tsv`, and the cohort runner is `scripts/run_confirmatory_cohort.sh`.
