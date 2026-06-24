# PEC signfix sweep — full report

_Generated 2026-06-20 23:35. Cell PEC only (2-exp combo: PEC_EGFR_OE + PEC_TGFB1_OE)._

Pipeline: 18 signfix PKNs × 5 binarization modes × 19 ζ (0.01–0.10 step 0.005) → BONESIS inference → select highest-ζ solution per combination → polish (connected network) → MaBoSS/MPBN validation vs literature perturbations.


## 1. PKN catalog (18 priors)

| name | fdr | method | corr_mode | log | edges | nodes | pos | neg | selfloops |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| combatseq_pearson_perexp_FDR001 | 1 | pearson | perexp | none | 6503 | 1083 | 5482 | 1021 | 10 |
| combatseq_pearson_perexp_FDR005 | 5 | pearson | perexp | none | 10367 | 1577 | 9230 | 1137 | 5 |
| combatseq_spearman_perexp_FDR001 | 1 | spearman | perexp | none | 6644 | 1139 | 5552 | 1092 | 10 |
| combatseq_spearman_perexp_FDR005 | 5 | spearman | perexp | none | 10054 | 1546 | 8844 | 1210 | 7 |
| combatseqlog2_pearson_perexp_FDR001 | 1 | pearson | perexp | log2-1pct | 7308 | 1152 | 6262 | 1046 | 9 |
| combatseqlog2_pearson_perexp_FDR005 | 5 | pearson | perexp | log2-1pct | 11434 | 1634 | 10191 | 1243 | 3 |
| raw_pearson_perexp_FDR001 | 1 | pearson | perexp | none | 8877 | 1274 | 7889 | 988 | 9 |
| raw_pearson_perexp_FDR005 | 5 | pearson | perexp | none | 14102 | 1791 | 12828 | 1274 | 3 |
| raw_spearman_perexp_FDR001 | 1 | spearman | perexp | none | 8080 | 1300 | 7021 | 1059 | 12 |
| raw_spearman_perexp_FDR005 | 5 | spearman | perexp | none | 12488 | 1721 | 11256 | 1232 | 7 |
| rawlog2_pearson_perexp_FDR001 | 1 | pearson | perexp | log2-1pct | 9684 | 1364 | 8695 | 989 | 6 |
| rawlog2_pearson_perexp_FDR005 | 5 | pearson | perexp | log2-1pct | 15001 | 1848 | 13678 | 1323 | 3 |
| uqcombat_pearson_perexp_FDR001 | 1 | pearson | perexp | none | 8664 | 1258 | 6718 | 1946 | 10 |
| uqcombat_pearson_perexp_FDR005 | 5 | pearson | perexp | none | 13952 | 1764 | 10693 | 3259 | 5 |
| uqcombat_pearson_pooled_FDR001 | 1 | pearson | pooled | none | 9283 | 1373 | 7380 | 1903 | 6 |
| uqcombat_pearson_pooled_FDR005 | 5 | pearson | pooled | none | 12798 | 1740 | 10027 | 2771 | 7 |
| uqlog_pearson_pooled_FDR001 | 1 | pearson | pooled | none | 25200 | 2240 | 15720 | 9480 | 4 |
| uqlog_pearson_pooled_FDR005 | 5 | pearson | pooled | none | 30698 | 2391 | 18919 | 11779 | 2 |


## 2. Inference solvability

- Cells: 1710 (18 PKN × 5 binmode × 19 ζ). Done: 1710. Solved: 763 (45% of done).

- Outcome tally: {'NO_SOLUTION': 946, 'SOLVED': 763, 'TIMEOUT': 1}


**Solve count by binarization:**

| binmode | solved | done | rate% |
| --- | --- | --- | --- |
| combatseq | 192 | 342 | 56.0 |
| uq | 170 | 342 | 50.0 |
| raw | 140 | 342 | 41.0 |
| uqcombat | 132 | 342 | 39.0 |
| uqlog | 129 | 342 | 38.0 |


**Solve count by PKN:**

| pkn | solved | done | rate% |
| --- | --- | --- | --- |
| combatseq_pearson_perexp_FDR001 | 55 | 95 | 58.0 |
| combatseqlog2_pearson_perexp_FDR001 | 55 | 95 | 58.0 |
| combatseq_pearson_perexp_FDR005 | 54 | 95 | 57.0 |
| uqcombat_pearson_pooled_FDR005 | 54 | 95 | 57.0 |
| uqcombat_pearson_pooled_FDR001 | 54 | 95 | 57.0 |
| combatseq_spearman_perexp_FDR005 | 51 | 95 | 54.0 |
| uqcombat_pearson_perexp_FDR005 | 51 | 95 | 54.0 |
| uqlog_pearson_pooled_FDR005 | 42 | 95 | 44.0 |
| combatseqlog2_pearson_perexp_FDR005 | 41 | 95 | 43.0 |
| uqlog_pearson_pooled_FDR001 | 40 | 95 | 42.0 |
| combatseq_spearman_perexp_FDR001 | 37 | 95 | 39.0 |
| raw_spearman_perexp_FDR005 | 35 | 95 | 37.0 |
| raw_spearman_perexp_FDR001 | 35 | 95 | 37.0 |
| raw_pearson_perexp_FDR005 | 35 | 95 | 37.0 |
| rawlog2_pearson_perexp_FDR005 | 35 | 95 | 37.0 |
| rawlog2_pearson_perexp_FDR001 | 35 | 95 | 37.0 |
| uqcombat_pearson_perexp_FDR001 | 28 | 95 | 29.0 |
| raw_pearson_perexp_FDR001 | 26 | 95 | 27.0 |


**Solvable ζ-band per (PKN, binmode)** — min/max ζ that solved:

| pkn | binmode | n_solved | zeta_min | zeta_max |
| --- | --- | --- | --- | --- |
| combatseq_pearson_perexp_FDR001 | combatseq | 11 | 0.01 | 0.06 |
| combatseq_pearson_perexp_FDR001 | raw | 13 | 0.01 | 0.07 |
| combatseq_pearson_perexp_FDR001 | uq | 15 | 0.01 | 0.08 |
| combatseq_pearson_perexp_FDR001 | uqcombat | 8 | 0.01 | 0.045 |
| combatseq_pearson_perexp_FDR001 | uqlog | 8 | 0.01 | 0.045 |
| combatseq_pearson_perexp_FDR005 | combatseq | 11 | 0.01 | 0.06 |
| combatseq_pearson_perexp_FDR005 | raw | 13 | 0.01 | 0.07 |
| combatseq_pearson_perexp_FDR005 | uq | 14 | 0.01 | 0.075 |
| combatseq_pearson_perexp_FDR005 | uqcombat | 8 | 0.01 | 0.045 |
| combatseq_pearson_perexp_FDR005 | uqlog | 8 | 0.01 | 0.045 |
| combatseq_spearman_perexp_FDR001 | combatseq | 11 | 0.01 | 0.06 |
| combatseq_spearman_perexp_FDR001 | raw | 4 | 0.01 | 0.025 |
| combatseq_spearman_perexp_FDR001 | uq | 15 | 0.01 | 0.08 |
| combatseq_spearman_perexp_FDR001 | uqcombat | 4 | 0.01 | 0.025 |
| combatseq_spearman_perexp_FDR001 | uqlog | 3 | 0.01 | 0.02 |
| combatseq_spearman_perexp_FDR005 | combatseq | 11 | 0.01 | 0.06 |
| combatseq_spearman_perexp_FDR005 | raw | 13 | 0.01 | 0.07 |
| combatseq_spearman_perexp_FDR005 | uq | 11 | 0.01 | 0.06 |
| combatseq_spearman_perexp_FDR005 | uqcombat | 8 | 0.01 | 0.045 |
| combatseq_spearman_perexp_FDR005 | uqlog | 8 | 0.01 | 0.045 |
| combatseqlog2_pearson_perexp_FDR001 | combatseq | 11 | 0.01 | 0.06 |
| combatseqlog2_pearson_perexp_FDR001 | raw | 13 | 0.01 | 0.07 |
| combatseqlog2_pearson_perexp_FDR001 | uq | 15 | 0.01 | 0.08 |
| combatseqlog2_pearson_perexp_FDR001 | uqcombat | 8 | 0.01 | 0.045 |
| combatseqlog2_pearson_perexp_FDR001 | uqlog | 8 | 0.01 | 0.045 |
| combatseqlog2_pearson_perexp_FDR005 | combatseq | 11 | 0.01 | 0.06 |
| combatseqlog2_pearson_perexp_FDR005 | raw | 3 | 0.01 | 0.02 |
| combatseqlog2_pearson_perexp_FDR005 | uq | 11 | 0.01 | 0.06 |
| combatseqlog2_pearson_perexp_FDR005 | uqcombat | 8 | 0.01 | 0.045 |
| combatseqlog2_pearson_perexp_FDR005 | uqlog | 8 | 0.01 | 0.045 |
| raw_pearson_perexp_FDR001 | combatseq | 11 | 0.01 | 0.06 |
| raw_pearson_perexp_FDR001 | raw | 2 | 0.01 | 0.015 |
| raw_pearson_perexp_FDR001 | uq | 6 | 0.01 | 0.035 |
| raw_pearson_perexp_FDR001 | uqcombat | 4 | 0.01 | 0.025 |
| raw_pearson_perexp_FDR001 | uqlog | 3 | 0.01 | 0.02 |
| raw_pearson_perexp_FDR005 | combatseq | 11 | 0.01 | 0.06 |
| raw_pearson_perexp_FDR005 | raw | 2 | 0.01 | 0.015 |
| raw_pearson_perexp_FDR005 | uq | 6 | 0.01 | 0.035 |
| raw_pearson_perexp_FDR005 | uqcombat | 8 | 0.01 | 0.045 |
| raw_pearson_perexp_FDR005 | uqlog | 8 | 0.01 | 0.045 |
| raw_spearman_perexp_FDR001 | combatseq | 11 | 0.01 | 0.06 |
| raw_spearman_perexp_FDR001 | raw | 2 | 0.01 | 0.015 |
| raw_spearman_perexp_FDR001 | uq | 6 | 0.01 | 0.035 |
| raw_spearman_perexp_FDR001 | uqcombat | 8 | 0.01 | 0.045 |
| raw_spearman_perexp_FDR001 | uqlog | 8 | 0.01 | 0.045 |
| raw_spearman_perexp_FDR005 | combatseq | 11 | 0.01 | 0.06 |
| raw_spearman_perexp_FDR005 | raw | 2 | 0.01 | 0.015 |
| raw_spearman_perexp_FDR005 | uq | 6 | 0.01 | 0.035 |
| raw_spearman_perexp_FDR005 | uqcombat | 8 | 0.01 | 0.045 |
| raw_spearman_perexp_FDR005 | uqlog | 8 | 0.01 | 0.045 |
| rawlog2_pearson_perexp_FDR001 | combatseq | 11 | 0.01 | 0.06 |
| rawlog2_pearson_perexp_FDR001 | raw | 2 | 0.01 | 0.015 |
| rawlog2_pearson_perexp_FDR001 | uq | 6 | 0.01 | 0.035 |
| rawlog2_pearson_perexp_FDR001 | uqcombat | 8 | 0.01 | 0.045 |
| rawlog2_pearson_perexp_FDR001 | uqlog | 8 | 0.01 | 0.045 |
| rawlog2_pearson_perexp_FDR005 | combatseq | 11 | 0.01 | 0.06 |
| rawlog2_pearson_perexp_FDR005 | raw | 2 | 0.01 | 0.015 |
| rawlog2_pearson_perexp_FDR005 | uq | 6 | 0.01 | 0.035 |
| rawlog2_pearson_perexp_FDR005 | uqcombat | 8 | 0.01 | 0.045 |
| rawlog2_pearson_perexp_FDR005 | uqlog | 8 | 0.01 | 0.045 |
| uqcombat_pearson_perexp_FDR001 | combatseq | 11 | 0.01 | 0.06 |
| uqcombat_pearson_perexp_FDR001 | raw | 4 | 0.01 | 0.025 |
| uqcombat_pearson_perexp_FDR001 | uq | 6 | 0.01 | 0.035 |
| uqcombat_pearson_perexp_FDR001 | uqcombat | 4 | 0.01 | 0.025 |
| uqcombat_pearson_perexp_FDR001 | uqlog | 3 | 0.01 | 0.02 |
| uqcombat_pearson_perexp_FDR005 | combatseq | 11 | 0.01 | 0.06 |
| uqcombat_pearson_perexp_FDR005 | raw | 13 | 0.01 | 0.07 |
| uqcombat_pearson_perexp_FDR005 | uq | 11 | 0.01 | 0.06 |
| uqcombat_pearson_perexp_FDR005 | uqcombat | 8 | 0.01 | 0.045 |
| uqcombat_pearson_perexp_FDR005 | uqlog | 8 | 0.01 | 0.045 |
| uqcombat_pearson_pooled_FDR001 | combatseq | 11 | 0.01 | 0.06 |
| uqcombat_pearson_pooled_FDR001 | raw | 13 | 0.01 | 0.07 |
| uqcombat_pearson_pooled_FDR001 | uq | 14 | 0.01 | 0.075 |
| uqcombat_pearson_pooled_FDR001 | uqcombat | 8 | 0.01 | 0.045 |
| uqcombat_pearson_pooled_FDR001 | uqlog | 8 | 0.01 | 0.045 |
| uqcombat_pearson_pooled_FDR005 | combatseq | 11 | 0.01 | 0.06 |
| uqcombat_pearson_pooled_FDR005 | raw | 13 | 0.01 | 0.07 |
| uqcombat_pearson_pooled_FDR005 | uq | 14 | 0.01 | 0.075 |
| uqcombat_pearson_pooled_FDR005 | uqcombat | 8 | 0.01 | 0.045 |
| uqcombat_pearson_pooled_FDR005 | uqlog | 8 | 0.01 | 0.045 |
| uqlog_pearson_pooled_FDR001 | combatseq | 7 | 0.01 | 0.04 |
| uqlog_pearson_pooled_FDR001 | raw | 13 | 0.01 | 0.07 |
| uqlog_pearson_pooled_FDR001 | uq | 4 | 0.01 | 0.025 |
| uqlog_pearson_pooled_FDR001 | uqcombat | 8 | 0.01 | 0.045 |
| uqlog_pearson_pooled_FDR001 | uqlog | 8 | 0.01 | 0.045 |
| uqlog_pearson_pooled_FDR005 | combatseq | 9 | 0.01 | 0.05 |
| uqlog_pearson_pooled_FDR005 | raw | 13 | 0.01 | 0.07 |
| uqlog_pearson_pooled_FDR005 | uq | 4 | 0.01 | 0.025 |
| uqlog_pearson_pooled_FDR005 | uqcombat | 8 | 0.01 | 0.045 |
| uqlog_pearson_pooled_FDR005 | uqlog | 8 | 0.01 | 0.045 |


**Figure — solvability heatmap (PEC):**

![pec solvability](/users/biocomp/duran/src/condor_sweep/signfix_matrix/report/solvability_pec.png)

`/users/biocomp/duran/src/condor_sweep/signfix_matrix/report/solvability_pec.png`


## 3. Selected solutions (highest-ζ solved per combination, 90)

| pkn | binmode | zeta |
| --- | --- | --- |
| combatseq_pearson_perexp_FDR001 | combatseq | 0.06 |
| combatseq_pearson_perexp_FDR001 | raw | 0.07 |
| combatseq_pearson_perexp_FDR001 | uq | 0.08 |
| combatseq_pearson_perexp_FDR001 | uqcombat | 0.045 |
| combatseq_pearson_perexp_FDR001 | uqlog | 0.045 |
| combatseq_pearson_perexp_FDR005 | combatseq | 0.06 |
| combatseq_pearson_perexp_FDR005 | raw | 0.07 |
| combatseq_pearson_perexp_FDR005 | uq | 0.075 |
| combatseq_pearson_perexp_FDR005 | uqcombat | 0.045 |
| combatseq_pearson_perexp_FDR005 | uqlog | 0.045 |
| combatseq_spearman_perexp_FDR001 | combatseq | 0.06 |
| combatseq_spearman_perexp_FDR001 | raw | 0.025 |
| combatseq_spearman_perexp_FDR001 | uq | 0.08 |
| combatseq_spearman_perexp_FDR001 | uqcombat | 0.025 |
| combatseq_spearman_perexp_FDR001 | uqlog | 0.02 |
| combatseq_spearman_perexp_FDR005 | combatseq | 0.06 |
| combatseq_spearman_perexp_FDR005 | raw | 0.07 |
| combatseq_spearman_perexp_FDR005 | uq | 0.06 |
| combatseq_spearman_perexp_FDR005 | uqcombat | 0.045 |
| combatseq_spearman_perexp_FDR005 | uqlog | 0.045 |
| combatseqlog2_pearson_perexp_FDR001 | combatseq | 0.06 |
| combatseqlog2_pearson_perexp_FDR001 | raw | 0.07 |
| combatseqlog2_pearson_perexp_FDR001 | uq | 0.08 |
| combatseqlog2_pearson_perexp_FDR001 | uqcombat | 0.045 |
| combatseqlog2_pearson_perexp_FDR001 | uqlog | 0.045 |
| combatseqlog2_pearson_perexp_FDR005 | combatseq | 0.06 |
| combatseqlog2_pearson_perexp_FDR005 | raw | 0.02 |
| combatseqlog2_pearson_perexp_FDR005 | uq | 0.06 |
| combatseqlog2_pearson_perexp_FDR005 | uqcombat | 0.045 |
| combatseqlog2_pearson_perexp_FDR005 | uqlog | 0.045 |
| raw_pearson_perexp_FDR001 | combatseq | 0.06 |
| raw_pearson_perexp_FDR001 | raw | 0.015 |
| raw_pearson_perexp_FDR001 | uq | 0.035 |
| raw_pearson_perexp_FDR001 | uqcombat | 0.025 |
| raw_pearson_perexp_FDR001 | uqlog | 0.02 |
| raw_pearson_perexp_FDR005 | combatseq | 0.06 |
| raw_pearson_perexp_FDR005 | raw | 0.015 |
| raw_pearson_perexp_FDR005 | uq | 0.035 |
| raw_pearson_perexp_FDR005 | uqcombat | 0.045 |
| raw_pearson_perexp_FDR005 | uqlog | 0.045 |
| raw_spearman_perexp_FDR001 | combatseq | 0.06 |
| raw_spearman_perexp_FDR001 | raw | 0.015 |
| raw_spearman_perexp_FDR001 | uq | 0.035 |
| raw_spearman_perexp_FDR001 | uqcombat | 0.045 |
| raw_spearman_perexp_FDR001 | uqlog | 0.045 |
| raw_spearman_perexp_FDR005 | combatseq | 0.06 |
| raw_spearman_perexp_FDR005 | raw | 0.015 |
| raw_spearman_perexp_FDR005 | uq | 0.035 |
| raw_spearman_perexp_FDR005 | uqcombat | 0.045 |
| raw_spearman_perexp_FDR005 | uqlog | 0.045 |
| rawlog2_pearson_perexp_FDR001 | combatseq | 0.06 |
| rawlog2_pearson_perexp_FDR001 | raw | 0.015 |
| rawlog2_pearson_perexp_FDR001 | uq | 0.035 |
| rawlog2_pearson_perexp_FDR001 | uqcombat | 0.045 |
| rawlog2_pearson_perexp_FDR001 | uqlog | 0.045 |
| rawlog2_pearson_perexp_FDR005 | combatseq | 0.06 |
| rawlog2_pearson_perexp_FDR005 | raw | 0.015 |
| rawlog2_pearson_perexp_FDR005 | uq | 0.035 |
| rawlog2_pearson_perexp_FDR005 | uqcombat | 0.045 |
| rawlog2_pearson_perexp_FDR005 | uqlog | 0.045 |
| uqcombat_pearson_perexp_FDR001 | combatseq | 0.06 |
| uqcombat_pearson_perexp_FDR001 | raw | 0.025 |
| uqcombat_pearson_perexp_FDR001 | uq | 0.035 |
| uqcombat_pearson_perexp_FDR001 | uqcombat | 0.025 |
| uqcombat_pearson_perexp_FDR001 | uqlog | 0.02 |
| uqcombat_pearson_perexp_FDR005 | combatseq | 0.06 |
| uqcombat_pearson_perexp_FDR005 | raw | 0.07 |
| uqcombat_pearson_perexp_FDR005 | uq | 0.06 |
| uqcombat_pearson_perexp_FDR005 | uqcombat | 0.045 |
| uqcombat_pearson_perexp_FDR005 | uqlog | 0.045 |
| uqcombat_pearson_pooled_FDR001 | combatseq | 0.06 |
| uqcombat_pearson_pooled_FDR001 | raw | 0.07 |
| uqcombat_pearson_pooled_FDR001 | uq | 0.075 |
| uqcombat_pearson_pooled_FDR001 | uqcombat | 0.045 |
| uqcombat_pearson_pooled_FDR001 | uqlog | 0.045 |
| uqcombat_pearson_pooled_FDR005 | combatseq | 0.06 |
| uqcombat_pearson_pooled_FDR005 | raw | 0.07 |
| uqcombat_pearson_pooled_FDR005 | uq | 0.075 |
| uqcombat_pearson_pooled_FDR005 | uqcombat | 0.045 |
| uqcombat_pearson_pooled_FDR005 | uqlog | 0.045 |
| uqlog_pearson_pooled_FDR001 | combatseq | 0.04 |
| uqlog_pearson_pooled_FDR001 | raw | 0.07 |
| uqlog_pearson_pooled_FDR001 | uq | 0.025 |
| uqlog_pearson_pooled_FDR001 | uqcombat | 0.045 |
| uqlog_pearson_pooled_FDR001 | uqlog | 0.045 |
| uqlog_pearson_pooled_FDR005 | combatseq | 0.05 |
| uqlog_pearson_pooled_FDR005 | raw | 0.07 |
| uqlog_pearson_pooled_FDR005 | uq | 0.025 |
| uqlog_pearson_pooled_FDR005 | uqcombat | 0.045 |
| uqlog_pearson_pooled_FDR005 | uqlog | 0.045 |


## 4. Validation (async MaBoSS = PRIMARY; MPBN = cross-check)

Headline cell = **connected / constant-folded**, ranked by **Lenient** (most-probable terminal phenotype matches the literature) then **Gene%**. Scorable = testable experiments; Lenient = lenient passes; Strict = strict-phenotype passes; Specific = non-nil strict; Gene% = readout genes correct. **MaBoSS (asynchronous continuous-time — closer to biology) is primary**; MPBN (most-permissive) is the cross-check. MaBoSS runs on every folded model (all ≤1024 nodes after folding).


### MaBoSS (PRIMARY) — connected/folded, ranked by Lenient → Gene%


- Models scored: 90/90.


**Mean by binarization:**

| binmode | n | Lenient | Strict | GenePct |
| --- | --- | --- | --- | --- |
| raw | 18 | 3.9 | 3.7 | 62.7 |
| uqcombat | 18 | 3.4 | 3.2 | 63.8 |
| uq | 18 | 3.3 | 3.1 | 62.1 |
| uqlog | 18 | 3.3 | 3.1 | 63.8 |
| combatseq | 18 | 2.7 | 2.6 | 55.9 |


**Mean by PKN family:**

| family | n | Lenient | Strict | GenePct |
| --- | --- | --- | --- | --- |
| combatseqlog2_pearson_perexp | 10 | 4.0 | 4.0 | 68.3 |
| raw_pearson_perexp | 10 | 3.9 | 3.4 | 61.1 |
| combatseq_pearson_perexp | 10 | 3.8 | 3.3 | 68.7 |
| rawlog2_pearson_perexp | 10 | 3.8 | 3.6 | 56.5 |
| combatseq_spearman_perexp | 10 | 3.6 | 3.4 | 65.3 |
| uqcombat_pearson_perexp | 10 | 2.9 | 2.9 | 59.0 |
| raw_spearman_perexp | 10 | 2.8 | 2.5 | 66.1 |
| uqlog_pearson_pooled | 10 | 2.8 | 2.7 | 53.0 |
| uqcombat_pearson_pooled | 10 | 2.5 | 2.4 | 57.0 |


**FDR005 vs FDR001:**

| fdr | Lenient | Strict | GenePct |
| --- | --- | --- | --- |
| FDR001 | 3.5 | 3.3 | 62.1 |
| FDR005 | 3.2 | 2.9 | 61.2 |


**Full per-model (ranked by Lenient, then Gene%):**

| pkn | binmode | zeta | Scorable | Lenient | Strict | Specific | Nil | Gene% |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| raw_pearson_perexp_FDR001 | uq | 0.035 | 12.0 | 6.0 | 4.0 | 2.0 | 2.0 | 86.0 |
| combatseq_pearson_perexp_FDR005 | raw | 0.07 | 11.0 | 6.0 | 4.0 | 3.0 | 1.0 | 83.0 |
| combatseq_spearman_perexp_FDR001 | combatseq | 0.06 | 12.0 | 6.0 | 5.0 | 1.0 | 4.0 | 81.0 |
| rawlog2_pearson_perexp_FDR005 | uqcombat | 0.045 | 13.0 | 6.0 | 4.0 | 3.0 | 1.0 | 67.0 |
| combatseqlog2_pearson_perexp_FDR001 | uq | 0.08 | 12.0 | 5.0 | 5.0 | 4.0 | 1.0 | 89.0 |
| combatseq_pearson_perexp_FDR005 | uqlog | 0.045 | 10.0 | 5.0 | 3.0 | 3.0 | 0.0 | 79.0 |
| raw_pearson_perexp_FDR001 | uqcombat | 0.025 | 9.0 | 5.0 | 4.0 | 1.0 | 3.0 | 73.0 |
| raw_pearson_perexp_FDR001 | uqlog | 0.02 | 11.0 | 5.0 | 4.0 | 2.0 | 2.0 | 73.0 |
| combatseqlog2_pearson_perexp_FDR005 | uqlog | 0.045 | 13.0 | 5.0 | 5.0 | 4.0 | 1.0 | 72.0 |
| uqlog_pearson_pooled_FDR005 | raw | 0.07 | 12.0 | 5.0 | 5.0 | 2.0 | 3.0 | 70.0 |
| combatseq_spearman_perexp_FDR005 | raw | 0.07 | 12.0 | 5.0 | 4.0 | 3.0 | 1.0 | 69.0 |
| uqcombat_pearson_perexp_FDR001 | uqcombat | 0.025 | 11.0 | 5.0 | 5.0 | 3.0 | 2.0 | 69.0 |
| raw_pearson_perexp_FDR001 | raw | 0.015 | 12.0 | 5.0 | 5.0 | 2.0 | 3.0 | 67.0 |
| combatseqlog2_pearson_perexp_FDR001 | raw | 0.07 | 14.0 | 5.0 | 5.0 | 3.0 | 2.0 | 61.0 |
| combatseqlog2_pearson_perexp_FDR001 | uqlog | 0.045 | 13.0 | 5.0 | 5.0 | 3.0 | 2.0 | 61.0 |
| combatseqlog2_pearson_perexp_FDR001 | combatseq | 0.06 | 12.0 | 5.0 | 5.0 | 2.0 | 3.0 | 60.0 |
| rawlog2_pearson_perexp_FDR001 | uqcombat | 0.045 | 12.0 | 5.0 | 5.0 | 4.0 | 1.0 | 60.0 |
| uqlog_pearson_pooled_FDR001 | raw | 0.07 | 12.0 | 5.0 | 5.0 | 3.0 | 2.0 | 58.0 |
| rawlog2_pearson_perexp_FDR005 | uqlog | 0.045 | 12.0 | 5.0 | 5.0 | 3.0 | 2.0 | 54.0 |
| raw_pearson_perexp_FDR005 | uq | 0.035 | 13.0 | 5.0 | 5.0 | 1.0 | 4.0 | 48.0 |
| raw_spearman_perexp_FDR005 | uqcombat | 0.045 | 11.0 | 4.0 | 3.0 | 3.0 | 0.0 | 89.0 |
| uqcombat_pearson_perexp_FDR001 | combatseq | 0.06 | 9.0 | 4.0 | 4.0 | 1.0 | 3.0 | 83.0 |
| combatseq_pearson_perexp_FDR001 | combatseq | 0.06 | 10.0 | 4.0 | 4.0 | 1.0 | 3.0 | 77.0 |
| combatseq_pearson_perexp_FDR005 | uq | 0.075 | 11.0 | 4.0 | 4.0 | 3.0 | 1.0 | 77.0 |
| combatseq_spearman_perexp_FDR005 | uqlog | 0.045 | 13.0 | 4.0 | 4.0 | 4.0 | 0.0 | 76.0 |
| raw_spearman_perexp_FDR001 | uq | 0.035 | 12.0 | 4.0 | 3.0 | 3.0 | 0.0 | 72.0 |
| combatseq_spearman_perexp_FDR005 | uqcombat | 0.045 | 11.0 | 4.0 | 4.0 | 2.0 | 2.0 | 70.0 |
| combatseq_pearson_perexp_FDR001 | raw | 0.07 | 13.0 | 4.0 | 3.0 | 1.0 | 2.0 | 69.0 |
| combatseq_spearman_perexp_FDR001 | uq | 0.08 | 13.0 | 4.0 | 4.0 | 3.0 | 1.0 | 67.0 |
| raw_spearman_perexp_FDR001 | raw | 0.015 | 13.0 | 4.0 | 4.0 | 4.0 | 0.0 | 67.0 |
| uqcombat_pearson_pooled_FDR005 | raw | 0.07 | 11.0 | 4.0 | 4.0 | 4.0 | 0.0 | 67.0 |
| rawlog2_pearson_perexp_FDR001 | uq | 0.035 | 12.0 | 4.0 | 4.0 | 2.0 | 2.0 | 66.0 |
| combatseq_spearman_perexp_FDR001 | raw | 0.025 | 13.0 | 4.0 | 4.0 | 4.0 | 0.0 | 62.0 |
| combatseqlog2_pearson_perexp_FDR005 | raw | 0.02 | 11.0 | 4.0 | 4.0 | 3.0 | 1.0 | 62.0 |
| combatseqlog2_pearson_perexp_FDR005 | combatseq | 0.06 | 11.0 | 4.0 | 4.0 | 1.0 | 3.0 | 60.0 |
| raw_spearman_perexp_FDR005 | raw | 0.015 | 11.0 | 4.0 | 4.0 | 3.0 | 1.0 | 57.0 |
| combatseq_pearson_perexp_FDR005 | uqcombat | 0.045 | 12.0 | 4.0 | 4.0 | 3.0 | 1.0 | 56.0 |
| combatseq_pearson_perexp_FDR001 | uqlog | 0.045 | 13.0 | 4.0 | 4.0 | 4.0 | 0.0 | 55.0 |
| rawlog2_pearson_perexp_FDR001 | raw | 0.015 | 11.0 | 4.0 | 4.0 | 4.0 | 0.0 | 43.0 |
| combatseq_pearson_perexp_FDR001 | uqcombat | 0.045 | 12.0 | 3.0 | 3.0 | 3.0 | 0.0 | 86.0 |
| raw_spearman_perexp_FDR001 | combatseq | 0.06 | 11.0 | 3.0 | 2.0 | 0.0 | 2.0 | 77.0 |
| uqcombat_pearson_perexp_FDR001 | uqlog | 0.02 | 10.0 | 3.0 | 3.0 | 1.0 | 2.0 | 77.0 |
| rawlog2_pearson_perexp_FDR005 | raw | 0.015 | 13.0 | 3.0 | 3.0 | 3.0 | 0.0 | 76.0 |
| uqcombat_pearson_pooled_FDR001 | uqlog | 0.045 | 13.0 | 3.0 | 3.0 | 3.0 | 0.0 | 76.0 |
| uqcombat_pearson_perexp_FDR005 | raw | 0.07 | 12.0 | 3.0 | 3.0 | 3.0 | 0.0 | 64.0 |
| uqcombat_pearson_pooled_FDR005 | uq | 0.075 | 12.0 | 3.0 | 2.0 | 2.0 | 0.0 | 64.0 |
| combatseq_spearman_perexp_FDR001 | uqcombat | 0.025 | 12.0 | 3.0 | 3.0 | 2.0 | 1.0 | 63.0 |
| raw_pearson_perexp_FDR005 | uqcombat | 0.045 | 14.0 | 3.0 | 3.0 | 1.0 | 2.0 | 63.0 |
| uqcombat_pearson_pooled_FDR005 | uqlog | 0.045 | 11.0 | 3.0 | 3.0 | 1.0 | 2.0 | 63.0 |
| combatseqlog2_pearson_perexp_FDR005 | uq | 0.06 | 10.0 | 3.0 | 3.0 | 1.0 | 2.0 | 61.0 |
| uqcombat_pearson_pooled_FDR001 | uq | 0.075 | 12.0 | 3.0 | 3.0 | 0.0 | 3.0 | 61.0 |
| uqcombat_pearson_perexp_FDR005 | uq | 0.06 | 12.0 | 3.0 | 3.0 | 2.0 | 1.0 | 59.0 |
| raw_pearson_perexp_FDR005 | raw | 0.015 | 11.0 | 3.0 | 3.0 | 3.0 | 0.0 | 58.0 |
| combatseq_pearson_perexp_FDR001 | uq | 0.08 | 13.0 | 3.0 | 3.0 | 2.0 | 1.0 | 55.0 |
| raw_pearson_perexp_FDR005 | uqlog | 0.045 | 13.0 | 3.0 | 2.0 | 2.0 | 0.0 | 54.0 |
| raw_spearman_perexp_FDR001 | uqcombat | 0.045 | 13.0 | 3.0 | 3.0 | 2.0 | 1.0 | 52.0 |
| uqcombat_pearson_perexp_FDR005 | uqlog | 0.045 | 10.0 | 3.0 | 3.0 | 3.0 | 0.0 | 52.0 |
| uqlog_pearson_pooled_FDR001 | uqcombat | 0.045 | 10.0 | 3.0 | 3.0 | 3.0 | 0.0 | 52.0 |
| rawlog2_pearson_perexp_FDR001 | uqlog | 0.045 | 11.0 | 3.0 | 3.0 | 3.0 | 0.0 | 50.0 |
| raw_spearman_perexp_FDR001 | uqlog | 0.045 | 11.0 | 3.0 | 3.0 | 3.0 | 0.0 | 48.0 |
| rawlog2_pearson_perexp_FDR001 | combatseq | 0.06 | 11.0 | 3.0 | 3.0 | 3.0 | 0.0 | 48.0 |
| uqcombat_pearson_pooled_FDR005 | combatseq | 0.06 | 11.0 | 3.0 | 3.0 | 1.0 | 2.0 | 48.0 |
| uqlog_pearson_pooled_FDR005 | uqcombat | 0.045 | 12.0 | 3.0 | 3.0 | 3.0 | 0.0 | 48.0 |
| uqcombat_pearson_perexp_FDR005 | uqcombat | 0.045 | 11.0 | 3.0 | 3.0 | 1.0 | 2.0 | 46.0 |
| rawlog2_pearson_perexp_FDR005 | combatseq | 0.06 | 14.0 | 3.0 | 3.0 | 1.0 | 2.0 | 43.0 |
| uqcombat_pearson_perexp_FDR001 | uq | 0.035 | 11.0 | 3.0 | 3.0 | 2.0 | 1.0 | 42.0 |
| uqlog_pearson_pooled_FDR005 | combatseq | 0.05 | 11.0 | 3.0 | 3.0 | 1.0 | 2.0 | 40.0 |
| uqcombat_pearson_pooled_FDR001 | uqcombat | 0.045 | 12.0 | 3.0 | 3.0 | 3.0 | 0.0 | 39.0 |
| combatseqlog2_pearson_perexp_FDR001 | uqcombat | 0.045 | 11.0 | 2.0 | 2.0 | 1.0 | 1.0 | 81.0 |
| combatseqlog2_pearson_perexp_FDR005 | uqcombat | 0.045 | 12.0 | 2.0 | 2.0 | 2.0 | 0.0 | 76.0 |
| combatseq_spearman_perexp_FDR001 | uqlog | 0.02 | 9.0 | 2.0 | 2.0 | 2.0 | 0.0 | 62.0 |
| uqlog_pearson_pooled_FDR001 | uqlog | 0.045 | 10.0 | 2.0 | 1.0 | 1.0 | 0.0 | 61.0 |
| combatseq_spearman_perexp_FDR005 | uq | 0.06 | 12.0 | 2.0 | 2.0 | 2.0 | 0.0 | 60.0 |
| uqlog_pearson_pooled_FDR005 | uqlog | 0.045 | 9.0 | 2.0 | 2.0 | 2.0 | 0.0 | 59.0 |
| rawlog2_pearson_perexp_FDR005 | uq | 0.035 | 10.0 | 2.0 | 2.0 | 0.0 | 2.0 | 58.0 |
| raw_spearman_perexp_FDR005 | uq | 0.035 | 13.0 | 2.0 | 2.0 | 2.0 | 0.0 | 52.0 |
| raw_pearson_perexp_FDR005 | combatseq | 0.06 | 11.0 | 2.0 | 2.0 | 1.0 | 1.0 | 50.0 |
| uqcombat_pearson_pooled_FDR001 | raw | 0.07 | 11.0 | 2.0 | 2.0 | 1.0 | 1.0 | 50.0 |
| uqlog_pearson_pooled_FDR001 | uq | 0.025 | 12.0 | 2.0 | 2.0 | 1.0 | 1.0 | 46.0 |
| combatseq_spearman_perexp_FDR005 | combatseq | 0.06 | 12.0 | 2.0 | 2.0 | 2.0 | 0.0 | 43.0 |
| uqlog_pearson_pooled_FDR001 | combatseq | 0.04 | 11.0 | 2.0 | 2.0 | 2.0 | 0.0 | 42.0 |
| raw_pearson_perexp_FDR001 | combatseq | 0.06 | 12.0 | 2.0 | 2.0 | 1.0 | 1.0 | 39.0 |
| raw_spearman_perexp_FDR005 | combatseq | 0.06 | 13.0 | 1.0 | 1.0 | 0.0 | 1.0 | 70.0 |
| uqcombat_pearson_pooled_FDR005 | uqcombat | 0.045 | 12.0 | 1.0 | 1.0 | 1.0 | 0.0 | 58.0 |
| uqlog_pearson_pooled_FDR005 | uq | 0.025 | 12.0 | 1.0 | 1.0 | 0.0 | 1.0 | 54.0 |
| uqcombat_pearson_perexp_FDR005 | combatseq | 0.06 | 12.0 | 1.0 | 1.0 | 1.0 | 0.0 | 52.0 |
| combatseq_pearson_perexp_FDR005 | combatseq | 0.06 | 12.0 | 1.0 | 1.0 | 1.0 | 0.0 | 50.0 |
| uqcombat_pearson_perexp_FDR001 | raw | 0.025 | 12.0 | 1.0 | 1.0 | 1.0 | 0.0 | 46.0 |
| raw_spearman_perexp_FDR005 | uqlog | 0.045 | 11.0 | 0.0 | 0.0 | 0.0 | 0.0 | 77.0 |
| uqcombat_pearson_pooled_FDR001 | combatseq | 0.06 | 11.0 | 0.0 | 0.0 | 0.0 | 0.0 | 44.0 |

### MPBN (cross-check) — connected/folded, ranked by Lenient → Gene%


- Models scored: 90/90.


**Mean by binarization:**

| binmode | n | Lenient | Strict | GenePct |
| --- | --- | --- | --- | --- |
| raw | 18 | 3.8 | 3.8 | 57.2 |
| uqcombat | 18 | 3.8 | 3.7 | 55.1 |
| uqlog | 18 | 3.7 | 3.6 | 56.6 |
| uq | 18 | 3.3 | 3.2 | 55.4 |
| combatseq | 18 | 3.0 | 2.9 | 55.4 |


**Mean by PKN family:**

| family | n | Lenient | Strict | GenePct |
| --- | --- | --- | --- | --- |
| combatseqlog2_pearson_perexp | 10 | 4.7 | 4.6 | 60.8 |
| rawlog2_pearson_perexp | 10 | 4.2 | 4.2 | 53.2 |
| raw_pearson_perexp | 10 | 4.0 | 3.9 | 51.0 |
| combatseq_pearson_perexp | 10 | 3.6 | 3.6 | 59.8 |
| raw_spearman_perexp | 10 | 3.6 | 3.5 | 56.3 |
| combatseq_spearman_perexp | 10 | 3.3 | 3.2 | 61.3 |
| uqcombat_pearson_pooled | 10 | 3.0 | 3.0 | 50.4 |
| uqlog_pearson_pooled | 10 | 2.8 | 2.7 | 52.2 |
| uqcombat_pearson_perexp | 10 | 2.5 | 2.5 | 58.5 |


**FDR005 vs FDR001:**

| fdr | Lenient | Strict | GenePct |
| --- | --- | --- | --- |
| FDR001 | 3.6 | 3.5 | 57.0 |
| FDR005 | 3.5 | 3.4 | 54.9 |


**Full per-model (ranked by Lenient, then Gene%):**

| pkn | binmode | zeta | Scorable | Lenient | Strict | Specific | Nil | Gene% |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| combatseqlog2_pearson_perexp_FDR001 | uq | 0.08 | 12.0 | 6.0 | 6.0 | 4.0 | 2.0 | 89.0 |
| raw_pearson_perexp_FDR001 | uq | 0.035 | 12.0 | 6.0 | 5.0 | 2.0 | 3.0 | 68.0 |
| combatseqlog2_pearson_perexp_FDR001 | uqcombat | 0.045 | 11.0 | 6.0 | 6.0 | 1.0 | 5.0 | 62.0 |
| rawlog2_pearson_perexp_FDR005 | raw | 0.015 | 13.0 | 6.0 | 6.0 | 2.0 | 4.0 | 62.0 |
| combatseqlog2_pearson_perexp_FDR005 | combatseq | 0.06 | 11.0 | 6.0 | 6.0 | 1.0 | 5.0 | 60.0 |
| combatseq_pearson_perexp_FDR001 | uqcombat | 0.045 | 12.0 | 6.0 | 6.0 | 3.0 | 3.0 | 57.0 |
| combatseqlog2_pearson_perexp_FDR001 | combatseq | 0.06 | 12.0 | 6.0 | 6.0 | 3.0 | 3.0 | 57.0 |
| raw_spearman_perexp_FDR005 | uqlog | 0.045 | 11.0 | 6.0 | 6.0 | 0.0 | 6.0 | 55.0 |
| uqcombat_pearson_pooled_FDR001 | uqlog | 0.045 | 13.0 | 6.0 | 6.0 | 2.0 | 4.0 | 52.0 |
| raw_spearman_perexp_FDR001 | combatseq | 0.06 | 11.0 | 5.0 | 4.0 | 2.0 | 2.0 | 81.0 |
| combatseq_spearman_perexp_FDR005 | uqlog | 0.045 | 13.0 | 5.0 | 5.0 | 3.0 | 2.0 | 76.0 |
| combatseq_pearson_perexp_FDR005 | raw | 0.07 | 11.0 | 5.0 | 5.0 | 3.0 | 2.0 | 70.0 |
| combatseqlog2_pearson_perexp_FDR005 | uqlog | 0.045 | 13.0 | 5.0 | 5.0 | 4.0 | 1.0 | 66.0 |
| uqlog_pearson_pooled_FDR005 | raw | 0.07 | 12.0 | 5.0 | 5.0 | 3.0 | 2.0 | 63.0 |
| combatseqlog2_pearson_perexp_FDR001 | raw | 0.07 | 14.0 | 5.0 | 5.0 | 3.0 | 2.0 | 61.0 |
| rawlog2_pearson_perexp_FDR001 | uqcombat | 0.045 | 12.0 | 5.0 | 5.0 | 4.0 | 1.0 | 60.0 |
| rawlog2_pearson_perexp_FDR005 | uqlog | 0.045 | 12.0 | 5.0 | 5.0 | 3.0 | 2.0 | 58.0 |
| combatseq_spearman_perexp_FDR005 | raw | 0.07 | 12.0 | 5.0 | 5.0 | 3.0 | 2.0 | 55.0 |
| raw_pearson_perexp_FDR001 | uqlog | 0.02 | 11.0 | 5.0 | 5.0 | 2.0 | 3.0 | 55.0 |
| raw_pearson_perexp_FDR001 | raw | 0.015 | 12.0 | 5.0 | 5.0 | 1.0 | 4.0 | 52.0 |
| rawlog2_pearson_perexp_FDR005 | uqcombat | 0.045 | 13.0 | 5.0 | 5.0 | 3.0 | 2.0 | 52.0 |
| raw_spearman_perexp_FDR005 | combatseq | 0.06 | 13.0 | 5.0 | 5.0 | 0.0 | 5.0 | 48.0 |
| uqcombat_pearson_pooled_FDR001 | uq | 0.075 | 12.0 | 5.0 | 5.0 | 1.0 | 4.0 | 48.0 |
| raw_pearson_perexp_FDR005 | uq | 0.035 | 13.0 | 5.0 | 5.0 | 1.0 | 4.0 | 45.0 |
| raw_pearson_perexp_FDR005 | uqcombat | 0.045 | 14.0 | 5.0 | 5.0 | 1.0 | 4.0 | 43.0 |
| combatseq_pearson_perexp_FDR001 | combatseq | 0.06 | 10.0 | 4.0 | 4.0 | 1.0 | 3.0 | 81.0 |
| raw_spearman_perexp_FDR005 | uqcombat | 0.045 | 11.0 | 4.0 | 4.0 | 1.0 | 3.0 | 70.0 |
| uqcombat_pearson_perexp_FDR001 | uqcombat | 0.025 | 11.0 | 4.0 | 4.0 | 4.0 | 0.0 | 69.0 |
| combatseq_spearman_perexp_FDR001 | uqcombat | 0.025 | 12.0 | 4.0 | 3.0 | 2.0 | 1.0 | 63.0 |
| raw_spearman_perexp_FDR001 | raw | 0.015 | 13.0 | 4.0 | 4.0 | 3.0 | 1.0 | 63.0 |
| combatseqlog2_pearson_perexp_FDR005 | raw | 0.02 | 11.0 | 4.0 | 4.0 | 3.0 | 1.0 | 62.0 |
| combatseq_spearman_perexp_FDR001 | uq | 0.08 | 13.0 | 4.0 | 4.0 | 3.0 | 1.0 | 61.0 |
| raw_pearson_perexp_FDR001 | uqcombat | 0.025 | 9.0 | 4.0 | 4.0 | 1.0 | 3.0 | 59.0 |
| rawlog2_pearson_perexp_FDR001 | uq | 0.035 | 12.0 | 4.0 | 4.0 | 2.0 | 2.0 | 59.0 |
| uqcombat_pearson_pooled_FDR005 | uq | 0.075 | 12.0 | 4.0 | 4.0 | 2.0 | 2.0 | 57.0 |
| rawlog2_pearson_perexp_FDR005 | uq | 0.035 | 10.0 | 4.0 | 4.0 | 0.0 | 4.0 | 54.0 |
| uqlog_pearson_pooled_FDR001 | raw | 0.07 | 12.0 | 4.0 | 4.0 | 2.0 | 2.0 | 54.0 |
| combatseq_pearson_perexp_FDR001 | uqlog | 0.045 | 13.0 | 4.0 | 4.0 | 4.0 | 0.0 | 52.0 |
| combatseq_spearman_perexp_FDR005 | uqcombat | 0.045 | 11.0 | 4.0 | 4.0 | 2.0 | 2.0 | 52.0 |
| combatseq_pearson_perexp_FDR005 | uqcombat | 0.045 | 12.0 | 4.0 | 4.0 | 1.0 | 3.0 | 50.0 |
| uqlog_pearson_pooled_FDR001 | uqlog | 0.045 | 10.0 | 4.0 | 4.0 | 2.0 | 2.0 | 50.0 |
| rawlog2_pearson_perexp_FDR001 | raw | 0.015 | 11.0 | 4.0 | 4.0 | 4.0 | 0.0 | 43.0 |
| combatseq_pearson_perexp_FDR001 | raw | 0.07 | 13.0 | 3.0 | 3.0 | 2.0 | 1.0 | 69.0 |
| uqlog_pearson_pooled_FDR005 | uqlog | 0.045 | 9.0 | 3.0 | 2.0 | 2.0 | 0.0 | 65.0 |
| uqcombat_pearson_perexp_FDR005 | combatseq | 0.06 | 12.0 | 3.0 | 3.0 | 3.0 | 0.0 | 62.0 |
| combatseq_spearman_perexp_FDR001 | raw | 0.025 | 13.0 | 3.0 | 3.0 | 3.0 | 0.0 | 59.0 |
| raw_spearman_perexp_FDR005 | raw | 0.015 | 11.0 | 3.0 | 3.0 | 2.0 | 1.0 | 57.0 |
| uqcombat_pearson_pooled_FDR005 | raw | 0.07 | 11.0 | 3.0 | 3.0 | 3.0 | 0.0 | 57.0 |
| combatseq_pearson_perexp_FDR005 | uqlog | 0.045 | 10.0 | 3.0 | 3.0 | 0.0 | 3.0 | 54.0 |
| combatseqlog2_pearson_perexp_FDR005 | uq | 0.06 | 10.0 | 3.0 | 2.0 | 1.0 | 1.0 | 54.0 |
| raw_pearson_perexp_FDR005 | raw | 0.015 | 11.0 | 3.0 | 3.0 | 3.0 | 0.0 | 54.0 |
| combatseqlog2_pearson_perexp_FDR005 | uqcombat | 0.045 | 12.0 | 3.0 | 3.0 | 1.0 | 2.0 | 52.0 |
| uqcombat_pearson_pooled_FDR005 | uqlog | 0.045 | 11.0 | 3.0 | 3.0 | 1.0 | 2.0 | 52.0 |
| rawlog2_pearson_perexp_FDR001 | uqlog | 0.045 | 11.0 | 3.0 | 3.0 | 3.0 | 0.0 | 50.0 |
| raw_spearman_perexp_FDR001 | uqlog | 0.045 | 11.0 | 3.0 | 3.0 | 2.0 | 1.0 | 48.0 |
| rawlog2_pearson_perexp_FDR001 | combatseq | 0.06 | 11.0 | 3.0 | 3.0 | 3.0 | 0.0 | 48.0 |
| uqcombat_pearson_perexp_FDR005 | raw | 0.07 | 12.0 | 3.0 | 3.0 | 3.0 | 0.0 | 48.0 |
| uqlog_pearson_pooled_FDR005 | uqcombat | 0.045 | 12.0 | 3.0 | 3.0 | 3.0 | 0.0 | 48.0 |
| raw_pearson_perexp_FDR005 | combatseq | 0.06 | 11.0 | 3.0 | 3.0 | 1.0 | 2.0 | 46.0 |
| rawlog2_pearson_perexp_FDR005 | combatseq | 0.06 | 14.0 | 3.0 | 3.0 | 0.0 | 3.0 | 46.0 |
| uqcombat_pearson_perexp_FDR001 | uq | 0.035 | 11.0 | 3.0 | 3.0 | 2.0 | 1.0 | 46.0 |
| uqcombat_pearson_perexp_FDR005 | uqcombat | 0.045 | 11.0 | 3.0 | 3.0 | 1.0 | 2.0 | 46.0 |
| combatseq_pearson_perexp_FDR001 | uq | 0.08 | 13.0 | 3.0 | 3.0 | 2.0 | 1.0 | 45.0 |
| combatseqlog2_pearson_perexp_FDR001 | uqlog | 0.045 | 13.0 | 3.0 | 3.0 | 3.0 | 0.0 | 45.0 |
| uqcombat_pearson_pooled_FDR005 | combatseq | 0.06 | 11.0 | 3.0 | 3.0 | 1.0 | 2.0 | 44.0 |
| uqcombat_pearson_pooled_FDR001 | uqcombat | 0.045 | 12.0 | 3.0 | 3.0 | 3.0 | 0.0 | 39.0 |
| combatseq_spearman_perexp_FDR001 | combatseq | 0.06 | 12.0 | 2.0 | 2.0 | 1.0 | 1.0 | 78.0 |
| uqcombat_pearson_perexp_FDR001 | uqlog | 0.02 | 10.0 | 2.0 | 2.0 | 1.0 | 1.0 | 73.0 |
| combatseq_pearson_perexp_FDR005 | uq | 0.075 | 11.0 | 2.0 | 2.0 | 2.0 | 0.0 | 70.0 |
| combatseq_spearman_perexp_FDR001 | uqlog | 0.02 | 9.0 | 2.0 | 2.0 | 2.0 | 0.0 | 62.0 |
| uqlog_pearson_pooled_FDR001 | uqcombat | 0.045 | 10.0 | 2.0 | 2.0 | 2.0 | 0.0 | 60.0 |
| combatseq_spearman_perexp_FDR005 | uq | 0.06 | 12.0 | 2.0 | 2.0 | 1.0 | 1.0 | 57.0 |
| uqcombat_pearson_perexp_FDR005 | uqlog | 0.045 | 10.0 | 2.0 | 2.0 | 2.0 | 0.0 | 57.0 |
| uqcombat_pearson_perexp_FDR005 | uq | 0.06 | 12.0 | 2.0 | 2.0 | 1.0 | 1.0 | 56.0 |
| raw_spearman_perexp_FDR001 | uqcombat | 0.045 | 13.0 | 2.0 | 2.0 | 1.0 | 1.0 | 52.0 |
| combatseq_pearson_perexp_FDR005 | combatseq | 0.06 | 12.0 | 2.0 | 2.0 | 0.0 | 2.0 | 50.0 |
| combatseq_spearman_perexp_FDR005 | combatseq | 0.06 | 12.0 | 2.0 | 2.0 | 2.0 | 0.0 | 50.0 |
| uqcombat_pearson_perexp_FDR001 | raw | 0.025 | 12.0 | 2.0 | 2.0 | 2.0 | 0.0 | 50.0 |
| uqcombat_pearson_pooled_FDR001 | raw | 0.07 | 11.0 | 2.0 | 2.0 | 1.0 | 1.0 | 50.0 |
| raw_pearson_perexp_FDR005 | uqlog | 0.045 | 13.0 | 2.0 | 2.0 | 2.0 | 0.0 | 49.0 |
| uqlog_pearson_pooled_FDR001 | uq | 0.025 | 12.0 | 2.0 | 2.0 | 1.0 | 1.0 | 46.0 |
| raw_spearman_perexp_FDR005 | uq | 0.035 | 13.0 | 2.0 | 2.0 | 2.0 | 0.0 | 45.0 |
| raw_spearman_perexp_FDR001 | uq | 0.035 | 12.0 | 2.0 | 2.0 | 2.0 | 0.0 | 44.0 |
| uqlog_pearson_pooled_FDR001 | combatseq | 0.04 | 11.0 | 2.0 | 2.0 | 2.0 | 0.0 | 42.0 |
| uqlog_pearson_pooled_FDR005 | combatseq | 0.05 | 11.0 | 2.0 | 2.0 | 0.0 | 2.0 | 40.0 |
| raw_pearson_perexp_FDR001 | combatseq | 0.06 | 12.0 | 2.0 | 2.0 | 1.0 | 1.0 | 39.0 |
| uqcombat_pearson_perexp_FDR001 | combatseq | 0.06 | 9.0 | 1.0 | 1.0 | 1.0 | 0.0 | 78.0 |
| uqcombat_pearson_pooled_FDR005 | uqcombat | 0.045 | 12.0 | 1.0 | 1.0 | 1.0 | 0.0 | 58.0 |
| uqlog_pearson_pooled_FDR005 | uq | 0.025 | 12.0 | 1.0 | 1.0 | 1.0 | 0.0 | 54.0 |
| uqcombat_pearson_pooled_FDR001 | combatseq | 0.06 | 11.0 | 0.0 | 0.0 | 0.0 | 0.0 | 47.0 |


### 4b. Robustness cross-check (engine / fold / variant)

Folding is semantics-preserving for protected readouts, and MPBN vs MaBoSS should agree — Strict should match across cells. (MaBoSS skipped for >1024-node nets → blanks.)


- **Engine agreement** (connected/folded MPBN vs MaBoSS Strict): 46/90 identical (mean|Δ|=0.84, max|Δ|=6).

- **Fold invariance** (connected MPBN folded vs unfolded Strict): 68/90 identical (mean|Δ|=0.31, max|Δ|=3).

- **Variant consistency** (folded MPBN connected vs full Strict): 35/90 identical (mean|Δ|=0.83, max|Δ|=3).


**Strict per cell (cf=connected/folded, cu=connected/unfolded, ff=full/folded):**

| pkn | binmode | zeta | cf_mpbn | cf_maboss | cu_mpbn | ff_mpbn |
| --- | --- | --- | --- | --- | --- | --- |
| combatseq_pearson_perexp_FDR001 | combatseq | 0.06 | 4.0 | 4.0 | 4.0 | 6.0 |
| combatseq_pearson_perexp_FDR001 | raw | 0.07 | 3.0 | 3.0 | 3.0 | 5.0 |
| combatseq_pearson_perexp_FDR001 | uq | 0.08 | 3.0 | 3.0 | 3.0 | 2.0 |
| combatseq_pearson_perexp_FDR001 | uqcombat | 0.045 | 6.0 | 3.0 | 6.0 | 5.0 |
| combatseq_pearson_perexp_FDR001 | uqlog | 0.045 | 4.0 | 4.0 | 4.0 | 3.0 |
| combatseq_pearson_perexp_FDR005 | combatseq | 0.06 | 2.0 | 1.0 | 2.0 | 1.0 |
| combatseq_pearson_perexp_FDR005 | raw | 0.07 | 5.0 | 4.0 | 5.0 | 6.0 |
| combatseq_pearson_perexp_FDR005 | uq | 0.075 | 2.0 | 4.0 | 2.0 | 2.0 |
| combatseq_pearson_perexp_FDR005 | uqcombat | 0.045 | 4.0 | 4.0 | 4.0 | 4.0 |
| combatseq_pearson_perexp_FDR005 | uqlog | 0.045 | 3.0 | 3.0 | 3.0 | 3.0 |
| combatseq_spearman_perexp_FDR001 | combatseq | 0.06 | 2.0 | 5.0 | 4.0 | 2.0 |
| combatseq_spearman_perexp_FDR001 | raw | 0.025 | 3.0 | 4.0 | 2.0 | 2.0 |
| combatseq_spearman_perexp_FDR001 | uq | 0.08 | 4.0 | 4.0 | 4.0 | 4.0 |
| combatseq_spearman_perexp_FDR001 | uqcombat | 0.025 | 3.0 | 3.0 | 3.0 | 3.0 |
| combatseq_spearman_perexp_FDR001 | uqlog | 0.02 | 2.0 | 2.0 | 2.0 | 5.0 |
| combatseq_spearman_perexp_FDR005 | combatseq | 0.06 | 2.0 | 2.0 | 2.0 | 1.0 |
| combatseq_spearman_perexp_FDR005 | raw | 0.07 | 5.0 | 4.0 | 5.0 | 6.0 |
| combatseq_spearman_perexp_FDR005 | uq | 0.06 | 2.0 | 2.0 | 2.0 | 1.0 |
| combatseq_spearman_perexp_FDR005 | uqcombat | 0.045 | 4.0 | 4.0 | 4.0 | 5.0 |
| combatseq_spearman_perexp_FDR005 | uqlog | 0.045 | 5.0 | 4.0 | 6.0 | 5.0 |
| combatseqlog2_pearson_perexp_FDR001 | combatseq | 0.06 | 6.0 | 5.0 | 6.0 | 7.0 |
| combatseqlog2_pearson_perexp_FDR001 | raw | 0.07 | 5.0 | 5.0 | 5.0 | 5.0 |
| combatseqlog2_pearson_perexp_FDR001 | uq | 0.08 | 6.0 | 5.0 | 6.0 | 6.0 |
| combatseqlog2_pearson_perexp_FDR001 | uqcombat | 0.045 | 6.0 | 2.0 | 3.0 | 4.0 |
| combatseqlog2_pearson_perexp_FDR001 | uqlog | 0.045 | 3.0 | 5.0 | 3.0 | 4.0 |
| combatseqlog2_pearson_perexp_FDR005 | combatseq | 0.06 | 6.0 | 4.0 | 4.0 | 5.0 |
| combatseqlog2_pearson_perexp_FDR005 | raw | 0.02 | 4.0 | 4.0 | 4.0 | 4.0 |
| combatseqlog2_pearson_perexp_FDR005 | uq | 0.06 | 2.0 | 3.0 | 2.0 | 3.0 |
| combatseqlog2_pearson_perexp_FDR005 | uqcombat | 0.045 | 3.0 | 2.0 | 3.0 | 3.0 |
| combatseqlog2_pearson_perexp_FDR005 | uqlog | 0.045 | 5.0 | 5.0 | 7.0 | 4.0 |
| raw_pearson_perexp_FDR001 | combatseq | 0.06 | 2.0 | 2.0 | 2.0 | 1.0 |
| raw_pearson_perexp_FDR001 | raw | 0.015 | 5.0 | 5.0 | 6.0 | 5.0 |
| raw_pearson_perexp_FDR001 | uq | 0.035 | 5.0 | 4.0 | 5.0 | 4.0 |
| raw_pearson_perexp_FDR001 | uqcombat | 0.025 | 4.0 | 4.0 | 4.0 | 4.0 |
| raw_pearson_perexp_FDR001 | uqlog | 0.02 | 5.0 | 4.0 | 4.0 | 4.0 |
| raw_pearson_perexp_FDR005 | combatseq | 0.06 | 3.0 | 2.0 | 2.0 | 4.0 |
| raw_pearson_perexp_FDR005 | raw | 0.015 | 3.0 | 3.0 | 3.0 | 4.0 |
| raw_pearson_perexp_FDR005 | uq | 0.035 | 5.0 | 5.0 | 5.0 | 4.0 |
| raw_pearson_perexp_FDR005 | uqcombat | 0.045 | 5.0 | 3.0 | 5.0 | 4.0 |
| raw_pearson_perexp_FDR005 | uqlog | 0.045 | 2.0 | 2.0 | 2.0 | 4.0 |
| raw_spearman_perexp_FDR001 | combatseq | 0.06 | 4.0 | 2.0 | 5.0 | 1.0 |
| raw_spearman_perexp_FDR001 | raw | 0.015 | 4.0 | 4.0 | 5.0 | 4.0 |
| raw_spearman_perexp_FDR001 | uq | 0.035 | 2.0 | 3.0 | 2.0 | 2.0 |
| raw_spearman_perexp_FDR001 | uqcombat | 0.045 | 2.0 | 3.0 | 3.0 | 1.0 |
| raw_spearman_perexp_FDR001 | uqlog | 0.045 | 3.0 | 3.0 | 3.0 | 3.0 |
| raw_spearman_perexp_FDR005 | combatseq | 0.06 | 5.0 | 1.0 | 5.0 | 5.0 |
| raw_spearman_perexp_FDR005 | raw | 0.015 | 3.0 | 4.0 | 4.0 | 4.0 |
| raw_spearman_perexp_FDR005 | uq | 0.035 | 2.0 | 2.0 | 2.0 | 2.0 |
| raw_spearman_perexp_FDR005 | uqcombat | 0.045 | 4.0 | 3.0 | 5.0 | 4.0 |
| raw_spearman_perexp_FDR005 | uqlog | 0.045 | 6.0 | 0.0 | 6.0 | 6.0 |
| rawlog2_pearson_perexp_FDR001 | combatseq | 0.06 | 3.0 | 3.0 | 3.0 | 1.0 |
| rawlog2_pearson_perexp_FDR001 | raw | 0.015 | 4.0 | 4.0 | 4.0 | 4.0 |
| rawlog2_pearson_perexp_FDR001 | uq | 0.035 | 4.0 | 4.0 | 5.0 | 4.0 |
| rawlog2_pearson_perexp_FDR001 | uqcombat | 0.045 | 5.0 | 5.0 | 4.0 | 5.0 |
| rawlog2_pearson_perexp_FDR001 | uqlog | 0.045 | 3.0 | 3.0 | 3.0 | 4.0 |
| rawlog2_pearson_perexp_FDR005 | combatseq | 0.06 | 3.0 | 3.0 | 4.0 | 3.0 |
| rawlog2_pearson_perexp_FDR005 | raw | 0.015 | 6.0 | 3.0 | 5.0 | 4.0 |
| rawlog2_pearson_perexp_FDR005 | uq | 0.035 | 4.0 | 2.0 | 4.0 | 6.0 |
| rawlog2_pearson_perexp_FDR005 | uqcombat | 0.045 | 5.0 | 4.0 | 5.0 | 4.0 |
| rawlog2_pearson_perexp_FDR005 | uqlog | 0.045 | 5.0 | 5.0 | 5.0 | 4.0 |
| uqcombat_pearson_perexp_FDR001 | combatseq | 0.06 | 1.0 | 4.0 | 3.0 | 3.0 |
| uqcombat_pearson_perexp_FDR001 | raw | 0.025 | 2.0 | 1.0 | 2.0 | 3.0 |
| uqcombat_pearson_perexp_FDR001 | uq | 0.035 | 3.0 | 3.0 | 3.0 | 4.0 |
| uqcombat_pearson_perexp_FDR001 | uqcombat | 0.025 | 4.0 | 5.0 | 4.0 | 4.0 |
| uqcombat_pearson_perexp_FDR001 | uqlog | 0.02 | 2.0 | 3.0 | 2.0 | 4.0 |
| uqcombat_pearson_perexp_FDR005 | combatseq | 0.06 | 3.0 | 1.0 | 3.0 | 1.0 |
| uqcombat_pearson_perexp_FDR005 | raw | 0.07 | 3.0 | 3.0 | 3.0 | 2.0 |
| uqcombat_pearson_perexp_FDR005 | uq | 0.06 | 2.0 | 3.0 | 2.0 | 2.0 |
| uqcombat_pearson_perexp_FDR005 | uqcombat | 0.045 | 3.0 | 3.0 | 3.0 | 5.0 |
| uqcombat_pearson_perexp_FDR005 | uqlog | 0.045 | 2.0 | 3.0 | 3.0 | 2.0 |
| uqcombat_pearson_pooled_FDR001 | combatseq | 0.06 | 0.0 | 0.0 | 0.0 | 2.0 |
| uqcombat_pearson_pooled_FDR001 | raw | 0.07 | 2.0 | 2.0 | 2.0 | 4.0 |
| uqcombat_pearson_pooled_FDR001 | uq | 0.075 | 5.0 | 3.0 | 5.0 | 5.0 |
| uqcombat_pearson_pooled_FDR001 | uqcombat | 0.045 | 3.0 | 3.0 | 3.0 | 2.0 |
| uqcombat_pearson_pooled_FDR001 | uqlog | 0.045 | 6.0 | 3.0 | 6.0 | 5.0 |
| uqcombat_pearson_pooled_FDR005 | combatseq | 0.06 | 3.0 | 3.0 | 3.0 | 3.0 |
| uqcombat_pearson_pooled_FDR005 | raw | 0.07 | 3.0 | 4.0 | 3.0 | 2.0 |
| uqcombat_pearson_pooled_FDR005 | uq | 0.075 | 4.0 | 2.0 | 3.0 | 3.0 |
| uqcombat_pearson_pooled_FDR005 | uqcombat | 0.045 | 1.0 | 1.0 | 1.0 | 4.0 |
| uqcombat_pearson_pooled_FDR005 | uqlog | 0.045 | 3.0 | 3.0 | 3.0 | 4.0 |
| uqlog_pearson_pooled_FDR001 | combatseq | 0.04 | 2.0 | 2.0 | 2.0 | 2.0 |
| uqlog_pearson_pooled_FDR001 | raw | 0.07 | 4.0 | 5.0 | 4.0 | 4.0 |
| uqlog_pearson_pooled_FDR001 | uq | 0.025 | 2.0 | 2.0 | 2.0 | 2.0 |
| uqlog_pearson_pooled_FDR001 | uqcombat | 0.045 | 2.0 | 3.0 | 2.0 | 3.0 |
| uqlog_pearson_pooled_FDR001 | uqlog | 0.045 | 4.0 | 1.0 | 4.0 | 4.0 |
| uqlog_pearson_pooled_FDR005 | combatseq | 0.05 | 2.0 | 3.0 | 2.0 | 3.0 |
| uqlog_pearson_pooled_FDR005 | raw | 0.07 | 5.0 | 5.0 | 5.0 | 5.0 |
| uqlog_pearson_pooled_FDR005 | uq | 0.025 | 1.0 | 1.0 | 1.0 | 0.0 |
| uqlog_pearson_pooled_FDR005 | uqcombat | 0.045 | 3.0 | 3.0 | 3.0 | 3.0 |
| uqlog_pearson_pooled_FDR005 | uqlog | 0.045 | 2.0 | 2.0 | 3.0 | 4.0 |


## 5. Figure index — per-model connected networks

Each selected model has `<model_dir>/network_connected.png` (+ `solution_connected.bnet`, `solution_cytoscape.sif/.xml`).


| pkn | binmode | zeta | network_connected.png |
| --- | --- | --- | --- |
| combatseq_pearson_perexp_FDR001 | combatseq | 0.06 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseq_pearson_perexp_FDR001_BINcombatseq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.06_maxcl3_seed123456/network_connected.png |
| combatseq_pearson_perexp_FDR001 | raw | 0.07 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseq_pearson_perexp_FDR001_BINraw/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.07_maxcl3_seed123456/network_connected.png |
| combatseq_pearson_perexp_FDR001 | uq | 0.08 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseq_pearson_perexp_FDR001_BINuq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.08_maxcl3_seed123456/network_connected.png |
| combatseq_pearson_perexp_FDR001 | uqcombat | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseq_pearson_perexp_FDR001_BINuqcombat/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| combatseq_pearson_perexp_FDR001 | uqlog | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseq_pearson_perexp_FDR001_BINuqlog/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| combatseq_pearson_perexp_FDR005 | combatseq | 0.06 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseq_pearson_perexp_FDR005_BINcombatseq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.06_maxcl3_seed123456/network_connected.png |
| combatseq_pearson_perexp_FDR005 | raw | 0.07 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseq_pearson_perexp_FDR005_BINraw/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.07_maxcl3_seed123456/network_connected.png |
| combatseq_pearson_perexp_FDR005 | uq | 0.075 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseq_pearson_perexp_FDR005_BINuq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.075_maxcl3_seed123456/network_connected.png |
| combatseq_pearson_perexp_FDR005 | uqcombat | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseq_pearson_perexp_FDR005_BINuqcombat/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| combatseq_pearson_perexp_FDR005 | uqlog | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseq_pearson_perexp_FDR005_BINuqlog/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| combatseq_spearman_perexp_FDR001 | combatseq | 0.06 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseq_spearman_perexp_FDR001_BINcombatseq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.06_maxcl3_seed123456/network_connected.png |
| combatseq_spearman_perexp_FDR001 | raw | 0.025 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseq_spearman_perexp_FDR001_BINraw/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| combatseq_spearman_perexp_FDR001 | uq | 0.08 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseq_spearman_perexp_FDR001_BINuq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.08_maxcl3_seed123456/network_connected.png |
| combatseq_spearman_perexp_FDR001 | uqcombat | 0.025 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseq_spearman_perexp_FDR001_BINuqcombat/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| combatseq_spearman_perexp_FDR001 | uqlog | 0.02 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseq_spearman_perexp_FDR001_BINuqlog/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.02_maxcl3_seed123456/network_connected.png |
| combatseq_spearman_perexp_FDR005 | combatseq | 0.06 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseq_spearman_perexp_FDR005_BINcombatseq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.06_maxcl3_seed123456/network_connected.png |
| combatseq_spearman_perexp_FDR005 | raw | 0.07 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseq_spearman_perexp_FDR005_BINraw/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.07_maxcl3_seed123456/network_connected.png |
| combatseq_spearman_perexp_FDR005 | uq | 0.06 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseq_spearman_perexp_FDR005_BINuq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.06_maxcl3_seed123456/network_connected.png |
| combatseq_spearman_perexp_FDR005 | uqcombat | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseq_spearman_perexp_FDR005_BINuqcombat/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| combatseq_spearman_perexp_FDR005 | uqlog | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseq_spearman_perexp_FDR005_BINuqlog/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| combatseqlog2_pearson_perexp_FDR001 | combatseq | 0.06 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseqlog2_pearson_perexp_FDR001_BINcombatseq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.06_maxcl3_seed123456/network_connected.png |
| combatseqlog2_pearson_perexp_FDR001 | raw | 0.07 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseqlog2_pearson_perexp_FDR001_BINraw/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.07_maxcl3_seed123456/network_connected.png |
| combatseqlog2_pearson_perexp_FDR001 | uq | 0.08 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseqlog2_pearson_perexp_FDR001_BINuq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.08_maxcl3_seed123456/network_connected.png |
| combatseqlog2_pearson_perexp_FDR001 | uqcombat | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseqlog2_pearson_perexp_FDR001_BINuqcombat/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| combatseqlog2_pearson_perexp_FDR001 | uqlog | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseqlog2_pearson_perexp_FDR001_BINuqlog/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| combatseqlog2_pearson_perexp_FDR005 | combatseq | 0.06 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseqlog2_pearson_perexp_FDR005_BINcombatseq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.06_maxcl3_seed123456/network_connected.png |
| combatseqlog2_pearson_perexp_FDR005 | raw | 0.02 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseqlog2_pearson_perexp_FDR005_BINraw/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.02_maxcl3_seed123456/network_connected.png |
| combatseqlog2_pearson_perexp_FDR005 | uq | 0.06 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseqlog2_pearson_perexp_FDR005_BINuq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.06_maxcl3_seed123456/network_connected.png |
| combatseqlog2_pearson_perexp_FDR005 | uqcombat | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseqlog2_pearson_perexp_FDR005_BINuqcombat/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| combatseqlog2_pearson_perexp_FDR005 | uqlog | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_combatseqlog2_pearson_perexp_FDR005_BINuqlog/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| raw_pearson_perexp_FDR001 | combatseq | 0.06 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_raw_pearson_perexp_FDR001_BINcombatseq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.06_maxcl3_seed123456/network_connected.png |
| raw_pearson_perexp_FDR001 | raw | 0.015 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_raw_pearson_perexp_FDR001_BINraw/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.015_maxcl3_seed123456/network_connected.png |
| raw_pearson_perexp_FDR001 | uq | 0.035 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_raw_pearson_perexp_FDR001_BINuq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.035_maxcl3_seed123456/network_connected.png |
| raw_pearson_perexp_FDR001 | uqcombat | 0.025 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_raw_pearson_perexp_FDR001_BINuqcombat/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| raw_pearson_perexp_FDR001 | uqlog | 0.02 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_raw_pearson_perexp_FDR001_BINuqlog/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.02_maxcl3_seed123456/network_connected.png |
| raw_pearson_perexp_FDR005 | combatseq | 0.06 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_raw_pearson_perexp_FDR005_BINcombatseq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.06_maxcl3_seed123456/network_connected.png |
| raw_pearson_perexp_FDR005 | raw | 0.015 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_raw_pearson_perexp_FDR005_BINraw/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.015_maxcl3_seed123456/network_connected.png |
| raw_pearson_perexp_FDR005 | uq | 0.035 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_raw_pearson_perexp_FDR005_BINuq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.035_maxcl3_seed123456/network_connected.png |
| raw_pearson_perexp_FDR005 | uqcombat | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_raw_pearson_perexp_FDR005_BINuqcombat/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| raw_pearson_perexp_FDR005 | uqlog | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_raw_pearson_perexp_FDR005_BINuqlog/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| raw_spearman_perexp_FDR001 | combatseq | 0.06 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_raw_spearman_perexp_FDR001_BINcombatseq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.06_maxcl3_seed123456/network_connected.png |
| raw_spearman_perexp_FDR001 | raw | 0.015 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_raw_spearman_perexp_FDR001_BINraw/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.015_maxcl3_seed123456/network_connected.png |
| raw_spearman_perexp_FDR001 | uq | 0.035 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_raw_spearman_perexp_FDR001_BINuq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.035_maxcl3_seed123456/network_connected.png |
| raw_spearman_perexp_FDR001 | uqcombat | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_raw_spearman_perexp_FDR001_BINuqcombat/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| raw_spearman_perexp_FDR001 | uqlog | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_raw_spearman_perexp_FDR001_BINuqlog/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| raw_spearman_perexp_FDR005 | combatseq | 0.06 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_raw_spearman_perexp_FDR005_BINcombatseq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.06_maxcl3_seed123456/network_connected.png |
| raw_spearman_perexp_FDR005 | raw | 0.015 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_raw_spearman_perexp_FDR005_BINraw/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.015_maxcl3_seed123456/network_connected.png |
| raw_spearman_perexp_FDR005 | uq | 0.035 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_raw_spearman_perexp_FDR005_BINuq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.035_maxcl3_seed123456/network_connected.png |
| raw_spearman_perexp_FDR005 | uqcombat | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_raw_spearman_perexp_FDR005_BINuqcombat/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| raw_spearman_perexp_FDR005 | uqlog | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_raw_spearman_perexp_FDR005_BINuqlog/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| rawlog2_pearson_perexp_FDR001 | combatseq | 0.06 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_rawlog2_pearson_perexp_FDR001_BINcombatseq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.06_maxcl3_seed123456/network_connected.png |
| rawlog2_pearson_perexp_FDR001 | raw | 0.015 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_rawlog2_pearson_perexp_FDR001_BINraw/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.015_maxcl3_seed123456/network_connected.png |
| rawlog2_pearson_perexp_FDR001 | uq | 0.035 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_rawlog2_pearson_perexp_FDR001_BINuq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.035_maxcl3_seed123456/network_connected.png |
| rawlog2_pearson_perexp_FDR001 | uqcombat | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_rawlog2_pearson_perexp_FDR001_BINuqcombat/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| rawlog2_pearson_perexp_FDR001 | uqlog | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_rawlog2_pearson_perexp_FDR001_BINuqlog/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| rawlog2_pearson_perexp_FDR005 | combatseq | 0.06 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_rawlog2_pearson_perexp_FDR005_BINcombatseq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.06_maxcl3_seed123456/network_connected.png |
| rawlog2_pearson_perexp_FDR005 | raw | 0.015 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_rawlog2_pearson_perexp_FDR005_BINraw/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.015_maxcl3_seed123456/network_connected.png |
| rawlog2_pearson_perexp_FDR005 | uq | 0.035 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_rawlog2_pearson_perexp_FDR005_BINuq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.035_maxcl3_seed123456/network_connected.png |
| rawlog2_pearson_perexp_FDR005 | uqcombat | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_rawlog2_pearson_perexp_FDR005_BINuqcombat/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| rawlog2_pearson_perexp_FDR005 | uqlog | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_rawlog2_pearson_perexp_FDR005_BINuqlog/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_perexp_FDR001 | combatseq | 0.06 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqcombat_pearson_perexp_FDR001_BINcombatseq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.06_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_perexp_FDR001 | raw | 0.025 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqcombat_pearson_perexp_FDR001_BINraw/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_perexp_FDR001 | uq | 0.035 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqcombat_pearson_perexp_FDR001_BINuq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.035_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_perexp_FDR001 | uqcombat | 0.025 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqcombat_pearson_perexp_FDR001_BINuqcombat/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_perexp_FDR001 | uqlog | 0.02 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqcombat_pearson_perexp_FDR001_BINuqlog/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.02_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_perexp_FDR005 | combatseq | 0.06 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqcombat_pearson_perexp_FDR005_BINcombatseq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.06_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_perexp_FDR005 | raw | 0.07 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqcombat_pearson_perexp_FDR005_BINraw/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.07_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_perexp_FDR005 | uq | 0.06 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqcombat_pearson_perexp_FDR005_BINuq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.06_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_perexp_FDR005 | uqcombat | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqcombat_pearson_perexp_FDR005_BINuqcombat/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_perexp_FDR005 | uqlog | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqcombat_pearson_perexp_FDR005_BINuqlog/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_pooled_FDR001 | combatseq | 0.06 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqcombat_pearson_pooled_FDR001_BINcombatseq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.06_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_pooled_FDR001 | raw | 0.07 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqcombat_pearson_pooled_FDR001_BINraw/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.07_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_pooled_FDR001 | uq | 0.075 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqcombat_pearson_pooled_FDR001_BINuq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.075_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_pooled_FDR001 | uqcombat | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqcombat_pearson_pooled_FDR001_BINuqcombat/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_pooled_FDR001 | uqlog | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqcombat_pearson_pooled_FDR001_BINuqlog/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_pooled_FDR005 | combatseq | 0.06 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqcombat_pearson_pooled_FDR005_BINcombatseq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.06_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_pooled_FDR005 | raw | 0.07 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqcombat_pearson_pooled_FDR005_BINraw/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.07_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_pooled_FDR005 | uq | 0.075 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqcombat_pearson_pooled_FDR005_BINuq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.075_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_pooled_FDR005 | uqcombat | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqcombat_pearson_pooled_FDR005_BINuqcombat/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_pooled_FDR005 | uqlog | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqcombat_pearson_pooled_FDR005_BINuqlog/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| uqlog_pearson_pooled_FDR001 | combatseq | 0.04 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqlog_pearson_pooled_FDR001_BINcombatseq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.04_maxcl3_seed123456/network_connected.png |
| uqlog_pearson_pooled_FDR001 | raw | 0.07 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqlog_pearson_pooled_FDR001_BINraw/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.07_maxcl3_seed123456/network_connected.png |
| uqlog_pearson_pooled_FDR001 | uq | 0.025 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqlog_pearson_pooled_FDR001_BINuq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| uqlog_pearson_pooled_FDR001 | uqcombat | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqlog_pearson_pooled_FDR001_BINuqcombat/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| uqlog_pearson_pooled_FDR001 | uqlog | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqlog_pearson_pooled_FDR001_BINuqlog/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| uqlog_pearson_pooled_FDR005 | combatseq | 0.05 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqlog_pearson_pooled_FDR005_BINcombatseq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.05_maxcl3_seed123456/network_connected.png |
| uqlog_pearson_pooled_FDR005 | raw | 0.07 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqlog_pearson_pooled_FDR005_BINraw/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.07_maxcl3_seed123456/network_connected.png |
| uqlog_pearson_pooled_FDR005 | uq | 0.025 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqlog_pearson_pooled_FDR005_BINuq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| uqlog_pearson_pooled_FDR005 | uqcombat | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqlog_pearson_pooled_FDR005_BINuqcombat/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| uqlog_pearson_pooled_FDR005 | uqlog | 0.045 | /projects/mending/Raul/Sweep_PEC/signfix_matrix/pec_uqlog_pearson_pooled_FDR005_BINuqlog/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |


## 6. Provenance

- PKNs: `src/01_prior_network/build_all_pkns.py` (+ `data/PKN_MANIFEST.tsv`)

- Inference: `condor_sweep/signfix_matrix/*.json`; outcomes `report/SOLVABILITY_LONG.tsv`

- Select/polish/validate/report: `src/04_validation/{select_signfix_solutions,batch_polish_signfix,signfix_validate_launcher,signfix_validation_summary,build_signfix_report}.py`

- Validation truth: `data/pec_data/validation_data/Pert_genes_val_PEC_expanded.tsv`

