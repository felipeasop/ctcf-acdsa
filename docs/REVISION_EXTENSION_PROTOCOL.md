# Extension protocol: fine grids, NR3C1 and STREME (exploratory)

Fixed on 23 November 2026, before any of the runs it describes. Every result under it is exploratory, and it does not change the confirmatory protocol (`docs/CONFIRMATORY_PROTOCOL.md`). Results are reported in either direction. The broad-grid results of CEBPB, USF1, ETS1 and REST were already known when the fine-grid rule was written.

## Fine grid for the added factors

A factor qualifies if both OOPS and ZOOPS recover its reference motif (TOMTOM p ≤ 0.05 with the factor's minimum overlap) in all 10 primary trajectories at 100% signal. On the day the protocol was fixed, CEBPB and USF1 qualified; ETS1 and REST did not.

The window is the pair of consecutive broad levels with the largest drop in mean AP, averaging OOPS and ZOOPS over the 10 primary trajectories; a tie goes to the higher pair. The fine grid has the four equally spaced levels inside that pair (`scripts/19_select_fine_windows.py`), and reuses the trajectories, seeds, positives, replacement order and MEME settings of the factor's broad grid. The analysis is the published conditional statistic with the trajectory bootstrap and leave-one-trajectory-out.

## NR3C1

A nuclear receptor was added, chosen before any run: A549 treated with 100 nM dexamethasone for 1 h (agonist-bound receptor), 3 biological replicates, no ENCODE ERROR or NOT_COMPLIANT audit. Experiment ENCSR919OXR, preferred-default IDR peaks ENCFF395FIP, JASPAR reference MA0113.4, width 15 (the reference length) and minimum overlap 12 (80%, rounded up). It runs on the same broad grid and settings as the other factors. A fine grid for NR3C1 is outside this protocol.

## STREME

STREME 5.5.9 runs on the primary input (input repeat 0) of every existing trajectory and level of each cohort: one motif at the cohort's width, order-2 shuffled controls, the cohort's order-2 background, and the trajectory's MEME seed. Its motifs are evaluated as the MEME ones, with the same held-out sequences, scorer, pseudocount, AP/AUROC and TOMTOM criteria. STREME is a second discovery method used as a benchmark and is not tuned.

## Deviations

1. **23 November, STREME width (approved by the first author before the affected runs finished).** The protocol, as fixed on 23 November, required the cohort's width. With `--w 10`, STREME returned a width-11 motif in 6 of the 60 GABPA runs (samples 1, 5 and 6 at 75%; samples 6, 8 and 9 at 100%), and the parser rejected them. These runs are now evaluated at the width STREME reported, with the same sequences, scorer, pseudocount and TOMTOM criteria, so that they are not dropped; both the requested and the reported widths are recorded. Before this change, the six widths, sites and E-values were known, as was the consensus of one run (`BRTGASTCAYV`, sample 1 at 75%). No AP or TOMTOM result of these runs had been computed.
2. **29 November, text.** This text was edited for readability; the rules are unchanged.
