# POD signfix sweep — full report

_Generated 2026-06-20 23:35. Cell POD only (4-exp combo: GPR124_OE + LATS2_OE + RARRES1_OE + VASN_KD)._

Pipeline: 18 signfix PKNs × 5 binarization modes × 19 ζ (0.01–0.10 step 0.005) → BONESIS inference → select highest-ζ solution per combination → polish (connected network) → MaBoSS/MPBN validation vs literature perturbations.


## 1. PKN catalog (18 priors)

| name | fdr | method | corr_mode | log | edges | nodes | pos | neg | selfloops |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| combatseq_pearson_perexp_FDR001 | 1 | pearson | perexp | none | 7715 | 1440 | 6907 | 808 | 5 |
| combatseq_pearson_perexp_FDR005 | 5 | pearson | perexp | none | 14330 | 1960 | 13286 | 1044 | 4 |
| combatseq_spearman_perexp_FDR001 | 1 | spearman | perexp | none | 7576 | 1465 | 6693 | 883 | 6 |
| combatseq_spearman_perexp_FDR005 | 5 | spearman | perexp | none | 11812 | 1843 | 10794 | 1018 | 5 |
| combatseqlog2_pearson_perexp_FDR001 | 1 | pearson | perexp | log2-1pct | 7379 | 1381 | 6529 | 850 | 6 |
| combatseqlog2_pearson_perexp_FDR005 | 5 | pearson | perexp | log2-1pct | 14137 | 1930 | 13050 | 1087 | 5 |
| raw_pearson_perexp_FDR001 | 1 | pearson | perexp | none | 21310 | 2069 | 20613 | 697 | 2 |
| raw_pearson_perexp_FDR005 | 5 | pearson | perexp | none | 29382 | 2344 | 28434 | 948 | 1 |
| raw_spearman_perexp_FDR001 | 1 | spearman | perexp | none | 17521 | 1974 | 16832 | 689 | 3 |
| raw_spearman_perexp_FDR005 | 5 | spearman | perexp | none | 25527 | 2301 | 24663 | 864 | 3 |
| rawlog2_pearson_perexp_FDR001 | 1 | pearson | perexp | log2-1pct | 20745 | 2061 | 20027 | 718 | 2 |
| rawlog2_pearson_perexp_FDR005 | 5 | pearson | perexp | log2-1pct | 29027 | 2352 | 28028 | 999 | 1 |
| uqcombat_pearson_perexp_FDR001 | 1 | pearson | perexp | none | 7980 | 1174 | 6062 | 1918 | 7 |
| uqcombat_pearson_perexp_FDR005 | 5 | pearson | perexp | none | 12614 | 1695 | 9579 | 3035 | 5 |
| uqcombat_pearson_pooled_FDR001 | 1 | pearson | pooled | none | 10644 | 1541 | 8347 | 2297 | 7 |
| uqcombat_pearson_pooled_FDR005 | 5 | pearson | pooled | none | 13833 | 1882 | 10768 | 3065 | 5 |
| uqlog_pearson_pooled_FDR001 | 1 | pearson | pooled | none | 24558 | 2437 | 18307 | 6251 | 2 |
| uqlog_pearson_pooled_FDR005 | 5 | pearson | pooled | none | 29527 | 2555 | 21500 | 8027 | 1 |


## 2. Inference solvability

- Cells: 1710 (18 PKN × 5 binmode × 19 ζ). Done: 1710. Solved: 389 (23% of done).

- Outcome tally: {'NO_SOLUTION': 1290, 'SOLVED': 389, 'TIMEOUT': 28, 'ERROR': 3}


**Solve count by binarization:**

| binmode | solved | done | rate% |
| --- | --- | --- | --- |
| uq | 90 | 342 | 26.0 |
| uqlog | 84 | 342 | 25.0 |
| uqcombat | 84 | 342 | 25.0 |
| combatseq | 66 | 342 | 19.0 |
| raw | 65 | 342 | 19.0 |


**Solve count by PKN:**

| pkn | solved | done | rate% |
| --- | --- | --- | --- |
| uqcombat_pearson_pooled_FDR005 | 38 | 95 | 40.0 |
| combatseq_spearman_perexp_FDR005 | 26 | 95 | 27.0 |
| uqcombat_pearson_pooled_FDR001 | 26 | 95 | 27.0 |
| uqlog_pearson_pooled_FDR001 | 25 | 95 | 26.0 |
| rawlog2_pearson_perexp_FDR005 | 24 | 95 | 25.0 |
| raw_pearson_perexp_FDR005 | 24 | 95 | 25.0 |
| raw_spearman_perexp_FDR005 | 23 | 95 | 24.0 |
| combatseq_spearman_perexp_FDR001 | 23 | 95 | 24.0 |
| uqlog_pearson_pooled_FDR005 | 21 | 95 | 22.0 |
| combatseq_pearson_perexp_FDR005 | 21 | 95 | 22.0 |
| combatseqlog2_pearson_perexp_FDR005 | 21 | 95 | 22.0 |
| raw_pearson_perexp_FDR001 | 20 | 95 | 21.0 |
| rawlog2_pearson_perexp_FDR001 | 19 | 95 | 20.0 |
| raw_spearman_perexp_FDR001 | 18 | 95 | 19.0 |
| uqcombat_pearson_perexp_FDR005 | 16 | 95 | 17.0 |
| combatseq_pearson_perexp_FDR001 | 15 | 95 | 16.0 |
| uqcombat_pearson_perexp_FDR001 | 15 | 95 | 16.0 |
| combatseqlog2_pearson_perexp_FDR001 | 14 | 95 | 15.0 |


**Solvable ζ-band per (PKN, binmode)** — min/max ζ that solved:

| pkn | binmode | n_solved | zeta_min | zeta_max |
| --- | --- | --- | --- | --- |
| combatseq_pearson_perexp_FDR001 | combatseq | 5 | 0.01 | 0.03 |
| combatseq_pearson_perexp_FDR001 | raw | 4 | 0.01 | 0.025 |
| combatseq_pearson_perexp_FDR001 | uq | 2 | 0.01 | 0.015 |
| combatseq_pearson_perexp_FDR001 | uqcombat | 2 | 0.01 | 0.015 |
| combatseq_pearson_perexp_FDR001 | uqlog | 2 | 0.01 | 0.015 |
| combatseq_pearson_perexp_FDR005 | combatseq | 1 | 0.01 | 0.01 |
| combatseq_pearson_perexp_FDR005 | raw | 4 | 0.01 | 0.025 |
| combatseq_pearson_perexp_FDR005 | uq | 6 | 0.01 | 0.035 |
| combatseq_pearson_perexp_FDR005 | uqcombat | 5 | 0.01 | 0.03 |
| combatseq_pearson_perexp_FDR005 | uqlog | 5 | 0.01 | 0.03 |
| combatseq_spearman_perexp_FDR001 | combatseq | 2 | 0.01 | 0.015 |
| combatseq_spearman_perexp_FDR001 | raw | 2 | 0.01 | 0.015 |
| combatseq_spearman_perexp_FDR001 | uq | 6 | 0.01 | 0.035 |
| combatseq_spearman_perexp_FDR001 | uqcombat | 7 | 0.01 | 0.04 |
| combatseq_spearman_perexp_FDR001 | uqlog | 6 | 0.01 | 0.035 |
| combatseq_spearman_perexp_FDR005 | combatseq | 4 | 0.01 | 0.025 |
| combatseq_spearman_perexp_FDR005 | raw | 6 | 0.01 | 0.035 |
| combatseq_spearman_perexp_FDR005 | uq | 6 | 0.01 | 0.035 |
| combatseq_spearman_perexp_FDR005 | uqcombat | 5 | 0.01 | 0.03 |
| combatseq_spearman_perexp_FDR005 | uqlog | 5 | 0.01 | 0.03 |
| combatseqlog2_pearson_perexp_FDR001 | combatseq | 5 | 0.01 | 0.03 |
| combatseqlog2_pearson_perexp_FDR001 | raw | 3 | 0.01 | 0.02 |
| combatseqlog2_pearson_perexp_FDR001 | uq | 2 | 0.01 | 0.015 |
| combatseqlog2_pearson_perexp_FDR001 | uqcombat | 2 | 0.01 | 0.015 |
| combatseqlog2_pearson_perexp_FDR001 | uqlog | 2 | 0.01 | 0.015 |
| combatseqlog2_pearson_perexp_FDR005 | combatseq | 1 | 0.01 | 0.01 |
| combatseqlog2_pearson_perexp_FDR005 | raw | 4 | 0.01 | 0.025 |
| combatseqlog2_pearson_perexp_FDR005 | uq | 6 | 0.01 | 0.035 |
| combatseqlog2_pearson_perexp_FDR005 | uqcombat | 5 | 0.01 | 0.03 |
| combatseqlog2_pearson_perexp_FDR005 | uqlog | 5 | 0.01 | 0.03 |
| raw_pearson_perexp_FDR001 | combatseq | 4 | 0.01 | 0.025 |
| raw_pearson_perexp_FDR001 | raw | 4 | 0.01 | 0.025 |
| raw_pearson_perexp_FDR001 | uq | 4 | 0.01 | 0.025 |
| raw_pearson_perexp_FDR001 | uqcombat | 4 | 0.01 | 0.025 |
| raw_pearson_perexp_FDR001 | uqlog | 4 | 0.01 | 0.025 |
| raw_pearson_perexp_FDR005 | combatseq | 4 | 0.01 | 0.025 |
| raw_pearson_perexp_FDR005 | raw | 5 | 0.01 | 0.03 |
| raw_pearson_perexp_FDR005 | uq | 5 | 0.01 | 0.03 |
| raw_pearson_perexp_FDR005 | uqcombat | 5 | 0.01 | 0.03 |
| raw_pearson_perexp_FDR005 | uqlog | 5 | 0.01 | 0.03 |
| raw_spearman_perexp_FDR001 | combatseq | 3 | 0.01 | 0.02 |
| raw_spearman_perexp_FDR001 | raw | 3 | 0.01 | 0.02 |
| raw_spearman_perexp_FDR001 | uq | 4 | 0.01 | 0.025 |
| raw_spearman_perexp_FDR001 | uqcombat | 4 | 0.01 | 0.025 |
| raw_spearman_perexp_FDR001 | uqlog | 4 | 0.01 | 0.025 |
| raw_spearman_perexp_FDR005 | combatseq | 4 | 0.01 | 0.025 |
| raw_spearman_perexp_FDR005 | raw | 3 | 0.01 | 0.02 |
| raw_spearman_perexp_FDR005 | uq | 6 | 0.01 | 0.035 |
| raw_spearman_perexp_FDR005 | uqcombat | 5 | 0.01 | 0.03 |
| raw_spearman_perexp_FDR005 | uqlog | 5 | 0.01 | 0.03 |
| rawlog2_pearson_perexp_FDR001 | combatseq | 4 | 0.01 | 0.025 |
| rawlog2_pearson_perexp_FDR001 | raw | 3 | 0.01 | 0.025 |
| rawlog2_pearson_perexp_FDR001 | uq | 4 | 0.01 | 0.025 |
| rawlog2_pearson_perexp_FDR001 | uqcombat | 4 | 0.01 | 0.025 |
| rawlog2_pearson_perexp_FDR001 | uqlog | 4 | 0.01 | 0.025 |
| rawlog2_pearson_perexp_FDR005 | combatseq | 4 | 0.01 | 0.025 |
| rawlog2_pearson_perexp_FDR005 | raw | 5 | 0.01 | 0.03 |
| rawlog2_pearson_perexp_FDR005 | uq | 5 | 0.01 | 0.03 |
| rawlog2_pearson_perexp_FDR005 | uqcombat | 5 | 0.01 | 0.03 |
| rawlog2_pearson_perexp_FDR005 | uqlog | 5 | 0.01 | 0.03 |
| uqcombat_pearson_perexp_FDR001 | raw | 3 | 0.01 | 0.02 |
| uqcombat_pearson_perexp_FDR001 | uq | 4 | 0.01 | 0.025 |
| uqcombat_pearson_perexp_FDR001 | uqcombat | 4 | 0.01 | 0.025 |
| uqcombat_pearson_perexp_FDR001 | uqlog | 4 | 0.01 | 0.025 |
| uqcombat_pearson_perexp_FDR005 | combatseq | 7 | 0.01 | 0.04 |
| uqcombat_pearson_perexp_FDR005 | raw | 3 | 0.01 | 0.02 |
| uqcombat_pearson_perexp_FDR005 | uq | 2 | 0.01 | 0.015 |
| uqcombat_pearson_perexp_FDR005 | uqcombat | 2 | 0.01 | 0.015 |
| uqcombat_pearson_perexp_FDR005 | uqlog | 2 | 0.01 | 0.015 |
| uqcombat_pearson_pooled_FDR001 | combatseq | 2 | 0.01 | 0.015 |
| uqcombat_pearson_pooled_FDR001 | raw | 3 | 0.01 | 0.02 |
| uqcombat_pearson_pooled_FDR001 | uq | 8 | 0.01 | 0.045 |
| uqcombat_pearson_pooled_FDR001 | uqcombat | 7 | 0.01 | 0.04 |
| uqcombat_pearson_pooled_FDR001 | uqlog | 6 | 0.01 | 0.035 |
| uqcombat_pearson_pooled_FDR005 | combatseq | 8 | 0.01 | 0.045 |
| uqcombat_pearson_pooled_FDR005 | raw | 3 | 0.01 | 0.02 |
| uqcombat_pearson_pooled_FDR005 | uq | 9 | 0.01 | 0.05 |
| uqcombat_pearson_pooled_FDR005 | uqcombat | 9 | 0.01 | 0.05 |
| uqcombat_pearson_pooled_FDR005 | uqlog | 9 | 0.01 | 0.05 |
| uqlog_pearson_pooled_FDR001 | combatseq | 4 | 0.01 | 0.025 |
| uqlog_pearson_pooled_FDR001 | raw | 3 | 0.01 | 0.02 |
| uqlog_pearson_pooled_FDR001 | uq | 7 | 0.01 | 0.04 |
| uqlog_pearson_pooled_FDR001 | uqcombat | 5 | 0.01 | 0.03 |
| uqlog_pearson_pooled_FDR001 | uqlog | 6 | 0.01 | 0.035 |
| uqlog_pearson_pooled_FDR005 | combatseq | 4 | 0.01 | 0.025 |
| uqlog_pearson_pooled_FDR005 | raw | 4 | 0.01 | 0.025 |
| uqlog_pearson_pooled_FDR005 | uq | 4 | 0.01 | 0.025 |
| uqlog_pearson_pooled_FDR005 | uqcombat | 4 | 0.01 | 0.025 |
| uqlog_pearson_pooled_FDR005 | uqlog | 5 | 0.01 | 0.03 |


**Figure — solvability heatmap (POD):**

![pod solvability](/users/biocomp/duran/src/condor_sweep/signfix_matrix/report/solvability_pod.png)

`/users/biocomp/duran/src/condor_sweep/signfix_matrix/report/solvability_pod.png`


## 3. Selected solutions (highest-ζ solved per combination, 89)

| pkn | binmode | zeta |
| --- | --- | --- |
| combatseq_pearson_perexp_FDR001 | combatseq | 0.03 |
| combatseq_pearson_perexp_FDR001 | raw | 0.025 |
| combatseq_pearson_perexp_FDR001 | uq | 0.015 |
| combatseq_pearson_perexp_FDR001 | uqcombat | 0.015 |
| combatseq_pearson_perexp_FDR001 | uqlog | 0.015 |
| combatseq_pearson_perexp_FDR005 | combatseq | 0.01 |
| combatseq_pearson_perexp_FDR005 | raw | 0.025 |
| combatseq_pearson_perexp_FDR005 | uq | 0.035 |
| combatseq_pearson_perexp_FDR005 | uqcombat | 0.03 |
| combatseq_pearson_perexp_FDR005 | uqlog | 0.03 |
| combatseq_spearman_perexp_FDR001 | combatseq | 0.015 |
| combatseq_spearman_perexp_FDR001 | raw | 0.015 |
| combatseq_spearman_perexp_FDR001 | uq | 0.035 |
| combatseq_spearman_perexp_FDR001 | uqcombat | 0.04 |
| combatseq_spearman_perexp_FDR001 | uqlog | 0.035 |
| combatseq_spearman_perexp_FDR005 | combatseq | 0.025 |
| combatseq_spearman_perexp_FDR005 | raw | 0.035 |
| combatseq_spearman_perexp_FDR005 | uq | 0.035 |
| combatseq_spearman_perexp_FDR005 | uqcombat | 0.03 |
| combatseq_spearman_perexp_FDR005 | uqlog | 0.03 |
| combatseqlog2_pearson_perexp_FDR001 | combatseq | 0.03 |
| combatseqlog2_pearson_perexp_FDR001 | raw | 0.02 |
| combatseqlog2_pearson_perexp_FDR001 | uq | 0.015 |
| combatseqlog2_pearson_perexp_FDR001 | uqcombat | 0.015 |
| combatseqlog2_pearson_perexp_FDR001 | uqlog | 0.015 |
| combatseqlog2_pearson_perexp_FDR005 | combatseq | 0.01 |
| combatseqlog2_pearson_perexp_FDR005 | raw | 0.025 |
| combatseqlog2_pearson_perexp_FDR005 | uq | 0.035 |
| combatseqlog2_pearson_perexp_FDR005 | uqcombat | 0.03 |
| combatseqlog2_pearson_perexp_FDR005 | uqlog | 0.03 |
| raw_pearson_perexp_FDR001 | combatseq | 0.025 |
| raw_pearson_perexp_FDR001 | raw | 0.025 |
| raw_pearson_perexp_FDR001 | uq | 0.025 |
| raw_pearson_perexp_FDR001 | uqcombat | 0.025 |
| raw_pearson_perexp_FDR001 | uqlog | 0.025 |
| raw_pearson_perexp_FDR005 | combatseq | 0.025 |
| raw_pearson_perexp_FDR005 | raw | 0.03 |
| raw_pearson_perexp_FDR005 | uq | 0.03 |
| raw_pearson_perexp_FDR005 | uqcombat | 0.03 |
| raw_pearson_perexp_FDR005 | uqlog | 0.03 |
| raw_spearman_perexp_FDR001 | combatseq | 0.02 |
| raw_spearman_perexp_FDR001 | raw | 0.02 |
| raw_spearman_perexp_FDR001 | uq | 0.025 |
| raw_spearman_perexp_FDR001 | uqcombat | 0.025 |
| raw_spearman_perexp_FDR001 | uqlog | 0.025 |
| raw_spearman_perexp_FDR005 | combatseq | 0.025 |
| raw_spearman_perexp_FDR005 | raw | 0.02 |
| raw_spearman_perexp_FDR005 | uq | 0.035 |
| raw_spearman_perexp_FDR005 | uqcombat | 0.03 |
| raw_spearman_perexp_FDR005 | uqlog | 0.03 |
| rawlog2_pearson_perexp_FDR001 | combatseq | 0.025 |
| rawlog2_pearson_perexp_FDR001 | raw | 0.025 |
| rawlog2_pearson_perexp_FDR001 | uq | 0.025 |
| rawlog2_pearson_perexp_FDR001 | uqcombat | 0.025 |
| rawlog2_pearson_perexp_FDR001 | uqlog | 0.025 |
| rawlog2_pearson_perexp_FDR005 | combatseq | 0.025 |
| rawlog2_pearson_perexp_FDR005 | raw | 0.03 |
| rawlog2_pearson_perexp_FDR005 | uq | 0.03 |
| rawlog2_pearson_perexp_FDR005 | uqcombat | 0.03 |
| rawlog2_pearson_perexp_FDR005 | uqlog | 0.03 |
| uqcombat_pearson_perexp_FDR001 | raw | 0.02 |
| uqcombat_pearson_perexp_FDR001 | uq | 0.025 |
| uqcombat_pearson_perexp_FDR001 | uqcombat | 0.025 |
| uqcombat_pearson_perexp_FDR001 | uqlog | 0.025 |
| uqcombat_pearson_perexp_FDR005 | combatseq | 0.04 |
| uqcombat_pearson_perexp_FDR005 | raw | 0.02 |
| uqcombat_pearson_perexp_FDR005 | uq | 0.015 |
| uqcombat_pearson_perexp_FDR005 | uqcombat | 0.015 |
| uqcombat_pearson_perexp_FDR005 | uqlog | 0.015 |
| uqcombat_pearson_pooled_FDR001 | combatseq | 0.015 |
| uqcombat_pearson_pooled_FDR001 | raw | 0.02 |
| uqcombat_pearson_pooled_FDR001 | uq | 0.045 |
| uqcombat_pearson_pooled_FDR001 | uqcombat | 0.04 |
| uqcombat_pearson_pooled_FDR001 | uqlog | 0.035 |
| uqcombat_pearson_pooled_FDR005 | combatseq | 0.045 |
| uqcombat_pearson_pooled_FDR005 | raw | 0.02 |
| uqcombat_pearson_pooled_FDR005 | uq | 0.05 |
| uqcombat_pearson_pooled_FDR005 | uqcombat | 0.05 |
| uqcombat_pearson_pooled_FDR005 | uqlog | 0.05 |
| uqlog_pearson_pooled_FDR001 | combatseq | 0.025 |
| uqlog_pearson_pooled_FDR001 | raw | 0.02 |
| uqlog_pearson_pooled_FDR001 | uq | 0.04 |
| uqlog_pearson_pooled_FDR001 | uqcombat | 0.03 |
| uqlog_pearson_pooled_FDR001 | uqlog | 0.035 |
| uqlog_pearson_pooled_FDR005 | combatseq | 0.025 |
| uqlog_pearson_pooled_FDR005 | raw | 0.025 |
| uqlog_pearson_pooled_FDR005 | uq | 0.025 |
| uqlog_pearson_pooled_FDR005 | uqcombat | 0.025 |
| uqlog_pearson_pooled_FDR005 | uqlog | 0.025 |


## 4. Validation (async MaBoSS = PRIMARY; MPBN = cross-check)

Headline cell = **connected / constant-folded**, ranked by **Lenient** (most-probable terminal phenotype matches the literature) then **Gene%**. Scorable = testable experiments; Lenient = lenient passes; Strict = strict-phenotype passes; Specific = non-nil strict; Gene% = readout genes correct. **MaBoSS (asynchronous continuous-time — closer to biology) is primary**; MPBN (most-permissive) is the cross-check. MaBoSS runs on every folded model (all ≤1024 nodes after folding).


### MaBoSS (PRIMARY) — connected/folded, ranked by Lenient → Gene%


- Models scored: 89/89.


**Mean by binarization:**

| binmode | n | Lenient | Strict | GenePct |
| --- | --- | --- | --- | --- |
| uq | 18 | 9.7 | 8.7 | 77.2 |
| uqlog | 18 | 9.6 | 8.4 | 74.7 |
| raw | 18 | 9.3 | 8.3 | 73.8 |
| uqcombat | 18 | 8.6 | 7.8 | 72.8 |
| combatseq | 17 | 7.5 | 6.9 | 73.5 |


**Mean by PKN family:**

| family | n | Lenient | Strict | GenePct |
| --- | --- | --- | --- | --- |
| combatseqlog2_pearson_perexp | 10 | 10.0 | 9.3 | 79.1 |
| uqlog_pearson_pooled | 10 | 9.6 | 8.8 | 70.7 |
| raw_spearman_perexp | 10 | 9.6 | 9.2 | 75.9 |
| raw_pearson_perexp | 10 | 9.5 | 8.6 | 77.9 |
| combatseq_spearman_perexp | 10 | 9.5 | 8.6 | 75.9 |
| combatseq_pearson_perexp | 10 | 8.8 | 7.4 | 75.4 |
| rawlog2_pearson_perexp | 10 | 8.4 | 7.5 | 77.9 |
| uqcombat_pearson_pooled | 10 | 7.4 | 6.2 | 69.4 |
| uqcombat_pearson_perexp | 9 | 7.3 | 6.8 | 66.9 |


**FDR005 vs FDR001:**

| fdr | Lenient | Strict | GenePct |
| --- | --- | --- | --- |
| FDR001 | 9.2 | 8.2 | 72.5 |
| FDR005 | 8.6 | 7.9 | 76.4 |


**Full per-model (ranked by Lenient, then Gene%):**

| pkn | binmode | zeta | Scorable | Lenient | Strict | Specific | Nil | Gene% |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| raw_spearman_perexp_FDR001 | uqcombat | 0.025 | 30.0 | 15.0 | 15.0 | 4.0 | 11.0 | 81.0 |
| raw_pearson_perexp_FDR001 | uq | 0.025 | 28.0 | 14.0 | 13.0 | 5.0 | 8.0 | 79.0 |
| raw_spearman_perexp_FDR001 | raw | 0.02 | 24.0 | 14.0 | 14.0 | 5.0 | 9.0 | 78.0 |
| combatseqlog2_pearson_perexp_FDR001 | combatseq | 0.03 | 27.0 | 13.0 | 12.0 | 1.0 | 11.0 | 91.0 |
| combatseqlog2_pearson_perexp_FDR001 | uqcombat | 0.015 | 29.0 | 13.0 | 12.0 | 5.0 | 7.0 | 81.0 |
| combatseq_pearson_perexp_FDR005 | uqcombat | 0.03 | 27.0 | 13.0 | 13.0 | 3.0 | 10.0 | 77.0 |
| raw_spearman_perexp_FDR005 | uqlog | 0.03 | 27.0 | 13.0 | 13.0 | 4.0 | 9.0 | 72.0 |
| combatseqlog2_pearson_perexp_FDR005 | uq | 0.035 | 22.0 | 12.0 | 11.0 | 2.0 | 9.0 | 96.0 |
| combatseq_spearman_perexp_FDR005 | uq | 0.035 | 25.0 | 12.0 | 11.0 | 6.0 | 5.0 | 87.0 |
| combatseq_pearson_perexp_FDR005 | uqlog | 0.03 | 23.0 | 12.0 | 10.0 | 3.0 | 7.0 | 84.0 |
| rawlog2_pearson_perexp_FDR005 | uq | 0.03 | 25.0 | 12.0 | 11.0 | 4.0 | 7.0 | 81.0 |
| uqlog_pearson_pooled_FDR001 | uqcombat | 0.03 | 27.0 | 12.0 | 11.0 | 3.0 | 8.0 | 81.0 |
| combatseq_spearman_perexp_FDR001 | uq | 0.035 | 25.0 | 12.0 | 10.0 | 2.0 | 8.0 | 80.0 |
| raw_spearman_perexp_FDR005 | uq | 0.035 | 22.0 | 12.0 | 11.0 | 1.0 | 10.0 | 80.0 |
| uqlog_pearson_pooled_FDR005 | uqcombat | 0.025 | 26.0 | 12.0 | 11.0 | 3.0 | 8.0 | 76.0 |
| uqcombat_pearson_pooled_FDR001 | uqlog | 0.035 | 24.0 | 12.0 | 10.0 | 4.0 | 6.0 | 67.0 |
| combatseqlog2_pearson_perexp_FDR005 | raw | 0.025 | 24.0 | 11.0 | 10.0 | 3.0 | 7.0 | 84.0 |
| raw_pearson_perexp_FDR005 | uqcombat | 0.03 | 19.0 | 11.0 | 10.0 | 2.0 | 8.0 | 84.0 |
| uqlog_pearson_pooled_FDR005 | uq | 0.025 | 20.0 | 11.0 | 11.0 | 3.0 | 8.0 | 78.0 |
| raw_pearson_perexp_FDR001 | uqlog | 0.025 | 22.0 | 11.0 | 9.0 | 0.0 | 9.0 | 77.0 |
| rawlog2_pearson_perexp_FDR001 | raw | 0.025 | 22.0 | 11.0 | 9.0 | 2.0 | 7.0 | 77.0 |
| uqcombat_pearson_pooled_FDR001 | raw | 0.02 | 23.0 | 11.0 | 9.0 | 0.0 | 9.0 | 77.0 |
| combatseq_pearson_perexp_FDR001 | raw | 0.025 | 24.0 | 11.0 | 9.0 | 4.0 | 5.0 | 76.0 |
| combatseq_spearman_perexp_FDR005 | uqlog | 0.03 | 25.0 | 11.0 | 10.0 | 1.0 | 9.0 | 74.0 |
| combatseqlog2_pearson_perexp_FDR001 | uqlog | 0.015 | 30.0 | 11.0 | 10.0 | 2.0 | 8.0 | 72.0 |
| uqlog_pearson_pooled_FDR001 | uqlog | 0.035 | 18.0 | 11.0 | 9.0 | 2.0 | 7.0 | 71.0 |
| combatseq_pearson_perexp_FDR005 | uq | 0.035 | 22.0 | 10.0 | 8.0 | 1.0 | 7.0 | 85.0 |
| raw_pearson_perexp_FDR001 | combatseq | 0.025 | 24.0 | 10.0 | 9.0 | 1.0 | 8.0 | 83.0 |
| rawlog2_pearson_perexp_FDR001 | uq | 0.025 | 18.0 | 10.0 | 9.0 | 1.0 | 8.0 | 82.0 |
| rawlog2_pearson_perexp_FDR005 | uqlog | 0.03 | 24.0 | 10.0 | 10.0 | 2.0 | 8.0 | 82.0 |
| uqcombat_pearson_pooled_FDR005 | raw | 0.02 | 26.0 | 10.0 | 7.0 | 3.0 | 4.0 | 82.0 |
| combatseq_pearson_perexp_FDR005 | combatseq | 0.01 | 21.0 | 10.0 | 10.0 | 2.0 | 8.0 | 79.0 |
| raw_pearson_perexp_FDR001 | raw | 0.025 | 25.0 | 10.0 | 9.0 | 3.0 | 6.0 | 77.0 |
| uqcombat_pearson_pooled_FDR001 | uq | 0.045 | 25.0 | 10.0 | 7.0 | 1.0 | 6.0 | 76.0 |
| uqcombat_pearson_perexp_FDR005 | uqlog | 0.015 | 28.0 | 10.0 | 10.0 | 1.0 | 9.0 | 73.0 |
| combatseq_spearman_perexp_FDR001 | combatseq | 0.015 | 25.0 | 10.0 | 10.0 | 4.0 | 6.0 | 71.0 |
| combatseq_spearman_perexp_FDR001 | uqcombat | 0.04 | 27.0 | 10.0 | 7.0 | 3.0 | 4.0 | 71.0 |
| raw_pearson_perexp_FDR005 | uqlog | 0.03 | 24.0 | 10.0 | 9.0 | 3.0 | 6.0 | 70.0 |
| uqcombat_pearson_perexp_FDR001 | uqlog | 0.025 | 28.0 | 10.0 | 9.0 | 2.0 | 7.0 | 66.0 |
| uqlog_pearson_pooled_FDR001 | uq | 0.04 | 25.0 | 10.0 | 8.0 | 1.0 | 7.0 | 65.0 |
| uqlog_pearson_pooled_FDR001 | raw | 0.02 | 26.0 | 10.0 | 10.0 | 4.0 | 6.0 | 64.0 |
| raw_pearson_perexp_FDR005 | uq | 0.03 | 22.0 | 9.0 | 7.0 | 3.0 | 4.0 | 83.0 |
| combatseq_spearman_perexp_FDR005 | combatseq | 0.025 | 20.0 | 9.0 | 9.0 | 3.0 | 6.0 | 79.0 |
| rawlog2_pearson_perexp_FDR005 | uqcombat | 0.03 | 22.0 | 9.0 | 7.0 | 2.0 | 5.0 | 79.0 |
| combatseqlog2_pearson_perexp_FDR001 | uq | 0.015 | 23.0 | 9.0 | 9.0 | 3.0 | 6.0 | 75.0 |
| rawlog2_pearson_perexp_FDR001 | uqlog | 0.025 | 20.0 | 9.0 | 8.0 | 2.0 | 6.0 | 75.0 |
| uqlog_pearson_pooled_FDR005 | raw | 0.025 | 19.0 | 9.0 | 9.0 | 2.0 | 7.0 | 75.0 |
| raw_spearman_perexp_FDR001 | uqlog | 0.025 | 23.0 | 9.0 | 8.0 | 1.0 | 7.0 | 73.0 |
| combatseqlog2_pearson_perexp_FDR001 | raw | 0.02 | 22.0 | 9.0 | 9.0 | 3.0 | 6.0 | 70.0 |
| uqcombat_pearson_perexp_FDR005 | combatseq | 0.04 | 27.0 | 9.0 | 9.0 | 4.0 | 5.0 | 68.0 |
| combatseq_spearman_perexp_FDR001 | uqlog | 0.035 | 20.0 | 8.0 | 6.0 | 1.0 | 5.0 | 87.0 |
| combatseqlog2_pearson_perexp_FDR005 | uqlog | 0.03 | 19.0 | 8.0 | 7.0 | 1.0 | 6.0 | 84.0 |
| rawlog2_pearson_perexp_FDR005 | raw | 0.03 | 22.0 | 8.0 | 8.0 | 0.0 | 8.0 | 84.0 |
| raw_spearman_perexp_FDR001 | combatseq | 0.02 | 20.0 | 8.0 | 8.0 | 1.0 | 7.0 | 79.0 |
| combatseq_pearson_perexp_FDR001 | combatseq | 0.03 | 23.0 | 8.0 | 6.0 | 0.0 | 6.0 | 78.0 |
| combatseq_pearson_perexp_FDR005 | raw | 0.025 | 24.0 | 8.0 | 5.0 | 1.0 | 4.0 | 76.0 |
| combatseq_spearman_perexp_FDR005 | uqcombat | 0.03 | 25.0 | 8.0 | 8.0 | 2.0 | 6.0 | 75.0 |
| uqcombat_pearson_perexp_FDR001 | uq | 0.025 | 21.0 | 8.0 | 7.0 | 2.0 | 5.0 | 75.0 |
| combatseqlog2_pearson_perexp_FDR005 | uqcombat | 0.03 | 23.0 | 8.0 | 7.0 | 3.0 | 4.0 | 73.0 |
| combatseq_spearman_perexp_FDR005 | raw | 0.035 | 20.0 | 8.0 | 8.0 | 1.0 | 7.0 | 72.0 |
| raw_spearman_perexp_FDR005 | raw | 0.02 | 22.0 | 8.0 | 8.0 | 2.0 | 6.0 | 72.0 |
| uqlog_pearson_pooled_FDR005 | uqlog | 0.025 | 20.0 | 8.0 | 7.0 | 0.0 | 7.0 | 72.0 |
| uqcombat_pearson_perexp_FDR005 | raw | 0.02 | 26.0 | 8.0 | 6.0 | 2.0 | 4.0 | 63.0 |
| uqcombat_pearson_perexp_FDR001 | raw | 0.02 | 24.0 | 8.0 | 7.0 | 1.0 | 6.0 | 59.0 |
| raw_pearson_perexp_FDR005 | combatseq | 0.025 | 16.0 | 7.0 | 7.0 | 3.0 | 4.0 | 83.0 |
| raw_spearman_perexp_FDR001 | uq | 0.025 | 25.0 | 7.0 | 7.0 | 2.0 | 5.0 | 76.0 |
| uqcombat_pearson_pooled_FDR005 | uq | 0.05 | 20.0 | 7.0 | 7.0 | 0.0 | 7.0 | 76.0 |
| uqcombat_pearson_perexp_FDR001 | uqcombat | 0.025 | 23.0 | 7.0 | 7.0 | 1.0 | 6.0 | 67.0 |
| combatseq_spearman_perexp_FDR001 | raw | 0.015 | 25.0 | 7.0 | 7.0 | 0.0 | 7.0 | 63.0 |
| raw_pearson_perexp_FDR001 | uqcombat | 0.025 | 23.0 | 7.0 | 7.0 | 2.0 | 5.0 | 63.0 |
| rawlog2_pearson_perexp_FDR001 | uqcombat | 0.025 | 21.0 | 7.0 | 5.0 | 1.0 | 4.0 | 60.0 |
| uqlog_pearson_pooled_FDR001 | combatseq | 0.025 | 22.0 | 7.0 | 6.0 | 1.0 | 5.0 | 58.0 |
| combatseq_pearson_perexp_FDR001 | uq | 0.015 | 25.0 | 7.0 | 7.0 | 2.0 | 5.0 | 57.0 |
| raw_pearson_perexp_FDR005 | raw | 0.03 | 21.0 | 6.0 | 6.0 | 5.0 | 1.0 | 80.0 |
| uqcombat_pearson_pooled_FDR005 | combatseq | 0.045 | 18.0 | 6.0 | 5.0 | 1.0 | 4.0 | 76.0 |
| uqcombat_pearson_pooled_FDR005 | uqcombat | 0.05 | 23.0 | 6.0 | 6.0 | 0.0 | 6.0 | 74.0 |
| uqlog_pearson_pooled_FDR005 | combatseq | 0.025 | 20.0 | 6.0 | 6.0 | 2.0 | 4.0 | 67.0 |
| combatseqlog2_pearson_perexp_FDR005 | combatseq | 0.01 | 19.0 | 6.0 | 6.0 | 0.0 | 6.0 | 65.0 |
| raw_spearman_perexp_FDR005 | combatseq | 0.025 | 28.0 | 6.0 | 4.0 | 1.0 | 3.0 | 65.0 |
| combatseq_pearson_perexp_FDR001 | uqlog | 0.015 | 24.0 | 5.0 | 3.0 | 3.0 | 0.0 | 79.0 |
| rawlog2_pearson_perexp_FDR001 | combatseq | 0.025 | 17.0 | 4.0 | 4.0 | 1.0 | 3.0 | 89.0 |
| raw_spearman_perexp_FDR005 | uqcombat | 0.03 | 15.0 | 4.0 | 4.0 | 2.0 | 2.0 | 83.0 |
| uqcombat_pearson_perexp_FDR005 | uqcombat | 0.015 | 19.0 | 4.0 | 4.0 | 1.0 | 3.0 | 72.0 |
| rawlog2_pearson_perexp_FDR005 | combatseq | 0.025 | 24.0 | 4.0 | 4.0 | 1.0 | 3.0 | 70.0 |
| uqcombat_pearson_pooled_FDR005 | uqlog | 0.05 | 25.0 | 4.0 | 4.0 | 1.0 | 3.0 | 67.0 |
| combatseq_pearson_perexp_FDR001 | uqcombat | 0.015 | 27.0 | 4.0 | 3.0 | 0.0 | 3.0 | 63.0 |
| uqcombat_pearson_pooled_FDR001 | uqcombat | 0.04 | 21.0 | 4.0 | 4.0 | 1.0 | 3.0 | 50.0 |
| uqcombat_pearson_pooled_FDR001 | combatseq | 0.015 | 20.0 | 4.0 | 3.0 | 0.0 | 3.0 | 49.0 |
| uqcombat_pearson_perexp_FDR005 | uq | 0.015 | 15.0 | 2.0 | 2.0 | 1.0 | 1.0 | 59.0 |

### MPBN (cross-check) — connected/folded, ranked by Lenient → Gene%


- Models scored: 89/89.


**Mean by binarization:**

| binmode | n | Lenient | Strict | GenePct |
| --- | --- | --- | --- | --- |
| uq | 18 | 9.8 | 9.6 | 65.1 |
| uqlog | 18 | 8.9 | 8.8 | 61.7 |
| uqcombat | 18 | 8.6 | 8.5 | 60.5 |
| raw | 18 | 8.4 | 8.4 | 63.5 |
| combatseq | 17 | 7.5 | 7.3 | 59.2 |


**Mean by PKN family:**

| family | n | Lenient | Strict | GenePct |
| --- | --- | --- | --- | --- |
| raw_pearson_perexp | 10 | 10.4 | 10.4 | 67.8 |
| raw_spearman_perexp | 10 | 10.0 | 9.8 | 61.9 |
| combatseqlog2_pearson_perexp | 10 | 9.9 | 9.7 | 64.6 |
| rawlog2_pearson_perexp | 10 | 8.7 | 8.7 | 63.0 |
| combatseq_spearman_perexp | 10 | 8.2 | 8.0 | 61.6 |
| uqlog_pearson_pooled | 10 | 8.2 | 8.1 | 60.6 |
| combatseq_pearson_perexp | 10 | 7.9 | 7.7 | 61.3 |
| uqcombat_pearson_pooled | 10 | 7.5 | 7.2 | 60.4 |
| uqcombat_pearson_perexp | 9 | 7.1 | 7.0 | 56.3 |


**FDR005 vs FDR001:**

| fdr | Lenient | Strict | GenePct |
| --- | --- | --- | --- |
| FDR001 | 8.7 | 8.6 | 61.3 |
| FDR005 | 8.6 | 8.5 | 62.7 |


**Full per-model (ranked by Lenient, then Gene%):**

| pkn | binmode | zeta | Scorable | Lenient | Strict | Specific | Nil | Gene% |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| raw_pearson_perexp_FDR001 | uq | 0.025 | 28.0 | 16.0 | 16.0 | 5.0 | 11.0 | 74.0 |
| combatseq_spearman_perexp_FDR005 | uq | 0.035 | 25.0 | 15.0 | 13.0 | 4.0 | 9.0 | 77.0 |
| raw_spearman_perexp_FDR001 | uqcombat | 0.025 | 30.0 | 15.0 | 15.0 | 2.0 | 13.0 | 66.0 |
| combatseqlog2_pearson_perexp_FDR001 | combatseq | 0.03 | 27.0 | 14.0 | 14.0 | 4.0 | 10.0 | 73.0 |
| uqlog_pearson_pooled_FDR005 | uqcombat | 0.025 | 26.0 | 13.0 | 12.0 | 5.0 | 7.0 | 74.0 |
| combatseq_pearson_perexp_FDR001 | uqlog | 0.015 | 24.0 | 13.0 | 13.0 | 2.0 | 11.0 | 71.0 |
| combatseq_spearman_perexp_FDR005 | uqlog | 0.03 | 25.0 | 13.0 | 13.0 | 2.0 | 11.0 | 70.0 |
| combatseqlog2_pearson_perexp_FDR005 | uq | 0.035 | 22.0 | 13.0 | 13.0 | 0.0 | 13.0 | 70.0 |
| uqcombat_pearson_pooled_FDR005 | raw | 0.02 | 26.0 | 12.0 | 12.0 | 4.0 | 8.0 | 84.0 |
| rawlog2_pearson_perexp_FDR001 | raw | 0.025 | 22.0 | 12.0 | 12.0 | 2.0 | 10.0 | 70.0 |
| raw_spearman_perexp_FDR001 | raw | 0.02 | 24.0 | 12.0 | 12.0 | 2.0 | 10.0 | 69.0 |
| raw_pearson_perexp_FDR001 | raw | 0.025 | 25.0 | 12.0 | 12.0 | 3.0 | 9.0 | 66.0 |
| rawlog2_pearson_perexp_FDR005 | uqlog | 0.03 | 24.0 | 12.0 | 12.0 | 2.0 | 10.0 | 66.0 |
| raw_spearman_perexp_FDR001 | uq | 0.025 | 25.0 | 12.0 | 12.0 | 4.0 | 8.0 | 64.0 |
| combatseq_pearson_perexp_FDR005 | uqcombat | 0.03 | 27.0 | 12.0 | 12.0 | 2.0 | 10.0 | 63.0 |
| combatseqlog2_pearson_perexp_FDR005 | raw | 0.025 | 24.0 | 12.0 | 12.0 | 2.0 | 10.0 | 63.0 |
| uqcombat_pearson_perexp_FDR005 | uqlog | 0.015 | 28.0 | 12.0 | 12.0 | 1.0 | 11.0 | 61.0 |
| uqcombat_pearson_pooled_FDR001 | raw | 0.02 | 23.0 | 11.0 | 11.0 | 1.0 | 10.0 | 77.0 |
| rawlog2_pearson_perexp_FDR001 | uq | 0.025 | 18.0 | 11.0 | 11.0 | 1.0 | 10.0 | 71.0 |
| raw_pearson_perexp_FDR001 | combatseq | 0.025 | 24.0 | 11.0 | 11.0 | 2.0 | 9.0 | 70.0 |
| uqcombat_pearson_pooled_FDR001 | uq | 0.045 | 25.0 | 11.0 | 8.0 | 1.0 | 7.0 | 69.0 |
| uqlog_pearson_pooled_FDR005 | uq | 0.025 | 20.0 | 11.0 | 11.0 | 3.0 | 8.0 | 68.0 |
| raw_pearson_perexp_FDR005 | uq | 0.03 | 22.0 | 11.0 | 11.0 | 3.0 | 8.0 | 67.0 |
| uqcombat_pearson_perexp_FDR001 | uqlog | 0.025 | 28.0 | 11.0 | 11.0 | 2.0 | 9.0 | 64.0 |
| raw_spearman_perexp_FDR005 | uq | 0.035 | 22.0 | 11.0 | 11.0 | 0.0 | 11.0 | 63.0 |
| raw_spearman_perexp_FDR005 | combatseq | 0.025 | 28.0 | 11.0 | 9.0 | 1.0 | 8.0 | 58.0 |
| raw_pearson_perexp_FDR005 | uqcombat | 0.03 | 19.0 | 10.0 | 10.0 | 1.0 | 9.0 | 73.0 |
| uqcombat_pearson_pooled_FDR001 | uqlog | 0.035 | 24.0 | 10.0 | 10.0 | 3.0 | 7.0 | 71.0 |
| combatseq_spearman_perexp_FDR001 | uq | 0.035 | 25.0 | 10.0 | 10.0 | 1.0 | 9.0 | 70.0 |
| raw_pearson_perexp_FDR005 | uqlog | 0.03 | 24.0 | 10.0 | 10.0 | 3.0 | 7.0 | 70.0 |
| uqlog_pearson_pooled_FDR001 | uqcombat | 0.03 | 27.0 | 10.0 | 10.0 | 3.0 | 7.0 | 68.0 |
| combatseq_pearson_perexp_FDR001 | uqcombat | 0.015 | 27.0 | 10.0 | 10.0 | 1.0 | 9.0 | 65.0 |
| combatseqlog2_pearson_perexp_FDR001 | uqlog | 0.015 | 30.0 | 10.0 | 9.0 | 1.0 | 8.0 | 63.0 |
| rawlog2_pearson_perexp_FDR005 | uq | 0.03 | 25.0 | 10.0 | 10.0 | 0.0 | 10.0 | 63.0 |
| raw_pearson_perexp_FDR001 | uqlog | 0.025 | 22.0 | 10.0 | 10.0 | 0.0 | 10.0 | 62.0 |
| combatseqlog2_pearson_perexp_FDR001 | uqcombat | 0.015 | 29.0 | 9.0 | 8.0 | 2.0 | 6.0 | 71.0 |
| combatseqlog2_pearson_perexp_FDR001 | uq | 0.015 | 23.0 | 9.0 | 9.0 | 2.0 | 7.0 | 70.0 |
| uqcombat_pearson_perexp_FDR005 | combatseq | 0.04 | 27.0 | 9.0 | 8.0 | 3.0 | 5.0 | 66.0 |
| combatseqlog2_pearson_perexp_FDR005 | uqcombat | 0.03 | 23.0 | 9.0 | 9.0 | 3.0 | 6.0 | 65.0 |
| uqcombat_pearson_pooled_FDR005 | uqcombat | 0.05 | 23.0 | 9.0 | 9.0 | 1.0 | 8.0 | 65.0 |
| uqlog_pearson_pooled_FDR001 | uqlog | 0.035 | 18.0 | 9.0 | 9.0 | 2.0 | 7.0 | 65.0 |
| rawlog2_pearson_perexp_FDR005 | uqcombat | 0.03 | 22.0 | 9.0 | 9.0 | 2.0 | 7.0 | 63.0 |
| raw_spearman_perexp_FDR005 | raw | 0.02 | 22.0 | 9.0 | 9.0 | 2.0 | 7.0 | 60.0 |
| raw_spearman_perexp_FDR005 | uqlog | 0.03 | 27.0 | 9.0 | 9.0 | 2.0 | 7.0 | 60.0 |
| rawlog2_pearson_perexp_FDR001 | combatseq | 0.025 | 17.0 | 9.0 | 9.0 | 0.0 | 9.0 | 57.0 |
| raw_spearman_perexp_FDR001 | combatseq | 0.02 | 20.0 | 9.0 | 9.0 | 1.0 | 8.0 | 55.0 |
| uqlog_pearson_pooled_FDR001 | uq | 0.04 | 25.0 | 9.0 | 9.0 | 2.0 | 7.0 | 54.0 |
| uqlog_pearson_pooled_FDR005 | raw | 0.025 | 19.0 | 8.0 | 8.0 | 1.0 | 7.0 | 75.0 |
| raw_pearson_perexp_FDR005 | combatseq | 0.025 | 16.0 | 8.0 | 8.0 | 2.0 | 6.0 | 71.0 |
| combatseq_pearson_perexp_FDR005 | uqlog | 0.03 | 23.0 | 8.0 | 7.0 | 3.0 | 4.0 | 69.0 |
| combatseqlog2_pearson_perexp_FDR005 | uqlog | 0.03 | 19.0 | 8.0 | 8.0 | 1.0 | 7.0 | 69.0 |
| uqcombat_pearson_perexp_FDR005 | uqcombat | 0.015 | 19.0 | 8.0 | 8.0 | 2.0 | 6.0 | 67.0 |
| raw_pearson_perexp_FDR005 | raw | 0.03 | 21.0 | 8.0 | 8.0 | 4.0 | 4.0 | 65.0 |
| raw_spearman_perexp_FDR001 | uqlog | 0.025 | 23.0 | 8.0 | 8.0 | 0.0 | 8.0 | 62.0 |
| combatseq_spearman_perexp_FDR005 | raw | 0.035 | 20.0 | 8.0 | 8.0 | 0.0 | 8.0 | 60.0 |
| raw_pearson_perexp_FDR001 | uqcombat | 0.025 | 23.0 | 8.0 | 8.0 | 3.0 | 5.0 | 60.0 |
| combatseq_spearman_perexp_FDR001 | raw | 0.015 | 25.0 | 8.0 | 8.0 | 1.0 | 7.0 | 57.0 |
| combatseqlog2_pearson_perexp_FDR001 | raw | 0.02 | 22.0 | 8.0 | 8.0 | 1.0 | 7.0 | 56.0 |
| combatseq_spearman_perexp_FDR001 | uqcombat | 0.04 | 27.0 | 8.0 | 8.0 | 2.0 | 6.0 | 44.0 |
| rawlog2_pearson_perexp_FDR005 | raw | 0.03 | 22.0 | 7.0 | 7.0 | 1.0 | 6.0 | 71.0 |
| combatseq_spearman_perexp_FDR005 | combatseq | 0.025 | 20.0 | 7.0 | 7.0 | 2.0 | 5.0 | 67.0 |
| combatseq_pearson_perexp_FDR005 | combatseq | 0.01 | 21.0 | 7.0 | 7.0 | 0.0 | 7.0 | 65.0 |
| uqcombat_pearson_pooled_FDR005 | uq | 0.05 | 20.0 | 7.0 | 7.0 | 0.0 | 7.0 | 60.0 |
| uqcombat_pearson_pooled_FDR005 | combatseq | 0.045 | 18.0 | 7.0 | 7.0 | 1.0 | 6.0 | 55.0 |
| uqlog_pearson_pooled_FDR001 | combatseq | 0.025 | 22.0 | 7.0 | 7.0 | 2.0 | 5.0 | 50.0 |
| rawlog2_pearson_perexp_FDR001 | uqlog | 0.025 | 20.0 | 7.0 | 7.0 | 1.0 | 6.0 | 47.0 |
| combatseqlog2_pearson_perexp_FDR005 | combatseq | 0.01 | 19.0 | 7.0 | 7.0 | 0.0 | 7.0 | 46.0 |
| uqcombat_pearson_perexp_FDR001 | uq | 0.025 | 21.0 | 6.0 | 6.0 | 3.0 | 3.0 | 65.0 |
| combatseq_pearson_perexp_FDR005 | uq | 0.035 | 22.0 | 6.0 | 6.0 | 1.0 | 5.0 | 62.0 |
| combatseq_pearson_perexp_FDR001 | combatseq | 0.03 | 23.0 | 6.0 | 6.0 | 0.0 | 6.0 | 59.0 |
| combatseq_pearson_perexp_FDR001 | raw | 0.025 | 24.0 | 6.0 | 5.0 | 0.0 | 5.0 | 59.0 |
| combatseq_pearson_perexp_FDR001 | uq | 0.015 | 25.0 | 6.0 | 6.0 | 2.0 | 4.0 | 54.0 |
| combatseq_spearman_perexp_FDR005 | uqcombat | 0.03 | 25.0 | 6.0 | 6.0 | 1.0 | 5.0 | 52.0 |
| uqlog_pearson_pooled_FDR005 | combatseq | 0.025 | 20.0 | 6.0 | 6.0 | 2.0 | 4.0 | 48.0 |
| uqcombat_pearson_perexp_FDR001 | uqcombat | 0.025 | 23.0 | 6.0 | 6.0 | 2.0 | 4.0 | 33.0 |
| uqlog_pearson_pooled_FDR001 | raw | 0.02 | 26.0 | 5.0 | 5.0 | 3.0 | 2.0 | 64.0 |
| rawlog2_pearson_perexp_FDR001 | uqcombat | 0.025 | 21.0 | 5.0 | 5.0 | 1.0 | 4.0 | 62.0 |
| rawlog2_pearson_perexp_FDR005 | combatseq | 0.025 | 24.0 | 5.0 | 5.0 | 0.0 | 5.0 | 60.0 |
| uqcombat_pearson_perexp_FDR005 | raw | 0.02 | 26.0 | 5.0 | 5.0 | 0.0 | 5.0 | 54.0 |
| combatseq_pearson_perexp_FDR005 | raw | 0.025 | 24.0 | 5.0 | 5.0 | 3.0 | 2.0 | 46.0 |
| raw_spearman_perexp_FDR005 | uqcombat | 0.03 | 15.0 | 4.0 | 4.0 | 2.0 | 2.0 | 62.0 |
| combatseq_spearman_perexp_FDR001 | combatseq | 0.015 | 25.0 | 4.0 | 4.0 | 1.0 | 3.0 | 59.0 |
| uqcombat_pearson_perexp_FDR001 | raw | 0.02 | 24.0 | 4.0 | 4.0 | 1.0 | 3.0 | 47.0 |
| uqcombat_pearson_pooled_FDR005 | uqlog | 0.05 | 25.0 | 4.0 | 4.0 | 1.0 | 3.0 | 40.0 |
| uqlog_pearson_pooled_FDR005 | uqlog | 0.025 | 20.0 | 4.0 | 4.0 | 0.0 | 4.0 | 40.0 |
| uqcombat_pearson_pooled_FDR001 | uqcombat | 0.04 | 21.0 | 4.0 | 4.0 | 2.0 | 2.0 | 36.0 |
| combatseq_spearman_perexp_FDR001 | uqlog | 0.035 | 20.0 | 3.0 | 3.0 | 0.0 | 3.0 | 60.0 |
| uqcombat_pearson_perexp_FDR005 | uq | 0.015 | 15.0 | 3.0 | 3.0 | 1.0 | 2.0 | 50.0 |
| uqcombat_pearson_pooled_FDR001 | combatseq | 0.015 | 20.0 | 0.0 | 0.0 | 0.0 | 0.0 | 47.0 |


### 4b. Robustness cross-check (engine / fold / variant)

Folding is semantics-preserving for protected readouts, and MPBN vs MaBoSS should agree — Strict should match across cells. (MaBoSS skipped for >1024-node nets → blanks.)


- **Engine agreement** (connected/folded MPBN vs MaBoSS Strict): 18/89 identical (mean|Δ|=1.87, max|Δ|=10).

- **Fold invariance** (connected MPBN folded vs unfolded Strict): 37/77 identical (mean|Δ|=1.14, max|Δ|=7).

- **Variant consistency** (folded MPBN connected vs full Strict): 4/87 identical (mean|Δ|=3.63, max|Δ|=11).


**Strict per cell (cf=connected/folded, cu=connected/unfolded, ff=full/folded):**

| pkn | binmode | zeta | cf_mpbn | cf_maboss | cu_mpbn | ff_mpbn |
| --- | --- | --- | --- | --- | --- | --- |
| combatseq_pearson_perexp_FDR001 | combatseq | 0.03 | 6.0 | 6.0 | 10.0 | 9.0 |
| combatseq_pearson_perexp_FDR001 | raw | 0.025 | 5.0 | 9.0 | 7.0 | 11.0 |
| combatseq_pearson_perexp_FDR001 | uq | 0.015 | 6.0 | 7.0 | 5.0 | 9.0 |
| combatseq_pearson_perexp_FDR001 | uqcombat | 0.015 | 10.0 | 3.0 | 10.0 | 12.0 |
| combatseq_pearson_perexp_FDR001 | uqlog | 0.015 | 13.0 | 3.0 | 11.0 | 11.0 |
| combatseq_pearson_perexp_FDR005 | combatseq | 0.01 | 7.0 | 10.0 | 7.0 | 10.0 |
| combatseq_pearson_perexp_FDR005 | raw | 0.025 | 5.0 | 5.0 | 4.0 | 8.0 |
| combatseq_pearson_perexp_FDR005 | uq | 0.035 | 6.0 | 8.0 | 8.0 | 13.0 |
| combatseq_pearson_perexp_FDR005 | uqcombat | 0.03 | 12.0 | 13.0 | 12.0 | 14.0 |
| combatseq_pearson_perexp_FDR005 | uqlog | 0.03 | 7.0 | 10.0 | 9.0 | 11.0 |
| combatseq_spearman_perexp_FDR001 | combatseq | 0.015 | 4.0 | 10.0 | 6.0 | 8.0 |
| combatseq_spearman_perexp_FDR001 | raw | 0.015 | 8.0 | 7.0 | 8.0 | 9.0 |
| combatseq_spearman_perexp_FDR001 | uq | 0.035 | 10.0 | 10.0 | 3.0 | 4.0 |
| combatseq_spearman_perexp_FDR001 | uqcombat | 0.04 | 8.0 | 7.0 | 4.0 | 4.0 |
| combatseq_spearman_perexp_FDR001 | uqlog | 0.035 | 3.0 | 6.0 | 4.0 | 12.0 |
| combatseq_spearman_perexp_FDR005 | combatseq | 0.025 | 7.0 | 9.0 | 9.0 | 12.0 |
| combatseq_spearman_perexp_FDR005 | raw | 0.035 | 8.0 | 8.0 | 8.0 | 11.0 |
| combatseq_spearman_perexp_FDR005 | uq | 0.035 | 13.0 | 11.0 | 10.0 | 10.0 |
| combatseq_spearman_perexp_FDR005 | uqcombat | 0.03 | 6.0 | 8.0 | 5.0 | 10.0 |
| combatseq_spearman_perexp_FDR005 | uqlog | 0.03 | 13.0 | 10.0 | 10.0 | 18.0 |
| combatseqlog2_pearson_perexp_FDR001 | combatseq | 0.03 | 14.0 | 12.0 | 11.0 | 10.0 |
| combatseqlog2_pearson_perexp_FDR001 | raw | 0.02 | 8.0 | 9.0 | 8.0 | 11.0 |
| combatseqlog2_pearson_perexp_FDR001 | uq | 0.015 | 9.0 | 9.0 | 10.0 | 13.0 |
| combatseqlog2_pearson_perexp_FDR001 | uqcombat | 0.015 | 8.0 | 12.0 | 11.0 | 11.0 |
| combatseqlog2_pearson_perexp_FDR001 | uqlog | 0.015 | 9.0 | 10.0 | 9.0 | 10.0 |
| combatseqlog2_pearson_perexp_FDR005 | combatseq | 0.01 | 7.0 | 6.0 | 7.0 | 14.0 |
| combatseqlog2_pearson_perexp_FDR005 | raw | 0.025 | 12.0 | 10.0 | 12.0 | 13.0 |
| combatseqlog2_pearson_perexp_FDR005 | uq | 0.035 | 13.0 | 11.0 | 10.0 | 12.0 |
| combatseqlog2_pearson_perexp_FDR005 | uqcombat | 0.03 | 9.0 | 7.0 | 8.0 | 13.0 |
| combatseqlog2_pearson_perexp_FDR005 | uqlog | 0.03 | 8.0 | 7.0 | 8.0 | 13.0 |
| raw_pearson_perexp_FDR001 | combatseq | 0.025 | 11.0 | 9.0 | 8.0 | 13.0 |
| raw_pearson_perexp_FDR001 | raw | 0.025 | 12.0 | 9.0 | 12.0 | 12.0 |
| raw_pearson_perexp_FDR001 | uq | 0.025 | 16.0 | 13.0 | 16.0 | 18.0 |
| raw_pearson_perexp_FDR001 | uqcombat | 0.025 | 8.0 | 7.0 | 8.0 | 15.0 |
| raw_pearson_perexp_FDR001 | uqlog | 0.025 | 10.0 | 9.0 | 10.0 | 16.0 |
| raw_pearson_perexp_FDR005 | combatseq | 0.025 | 8.0 | 7.0 | 8.0 | 13.0 |
| raw_pearson_perexp_FDR005 | raw | 0.03 | 8.0 | 6.0 | 11.0 | 16.0 |
| raw_pearson_perexp_FDR005 | uq | 0.03 | 11.0 | 7.0 | 11.0 | 14.0 |
| raw_pearson_perexp_FDR005 | uqcombat | 0.03 | 10.0 | 10.0 | 10.0 | 14.0 |
| raw_pearson_perexp_FDR005 | uqlog | 0.03 | 10.0 | 9.0 | 9.0 | 13.0 |
| raw_spearman_perexp_FDR001 | combatseq | 0.02 | 9.0 | 8.0 | 9.0 | 15.0 |
| raw_spearman_perexp_FDR001 | raw | 0.02 | 12.0 | 14.0 | 11.0 | 11.0 |
| raw_spearman_perexp_FDR001 | uq | 0.025 | 12.0 | 7.0 | 6.0 | 9.0 |
| raw_spearman_perexp_FDR001 | uqcombat | 0.025 | 15.0 | 15.0 | 15.0 | 14.0 |
| raw_spearman_perexp_FDR001 | uqlog | 0.025 | 8.0 | 8.0 | 9.0 | 13.0 |
| raw_spearman_perexp_FDR005 | combatseq | 0.025 | 9.0 | 4.0 | 7.0 | 6.0 |
| raw_spearman_perexp_FDR005 | raw | 0.02 | 9.0 | 8.0 | 9.0 | 14.0 |
| raw_spearman_perexp_FDR005 | uq | 0.035 | 11.0 | 11.0 | 12.0 | 14.0 |
| raw_spearman_perexp_FDR005 | uqcombat | 0.03 | 4.0 | 4.0 | 5.0 | 13.0 |
| raw_spearman_perexp_FDR005 | uqlog | 0.03 | 9.0 | 13.0 | 9.0 | 13.0 |
| rawlog2_pearson_perexp_FDR001 | combatseq | 0.025 | 9.0 | 4.0 | 9.0 | 11.0 |
| rawlog2_pearson_perexp_FDR001 | raw | 0.025 | 12.0 | 9.0 | 12.0 | 12.0 |
| rawlog2_pearson_perexp_FDR001 | uq | 0.025 | 11.0 | 9.0 | 11.0 | 15.0 |
| rawlog2_pearson_perexp_FDR001 | uqcombat | 0.025 | 5.0 | 5.0 | 8.0 | 11.0 |
| rawlog2_pearson_perexp_FDR001 | uqlog | 0.025 | 7.0 | 8.0 | 7.0 | 15.0 |
| rawlog2_pearson_perexp_FDR005 | combatseq | 0.025 | 5.0 | 4.0 | 5.0 | 10.0 |
| rawlog2_pearson_perexp_FDR005 | raw | 0.03 | 7.0 | 8.0 | 10.0 | 12.0 |
| rawlog2_pearson_perexp_FDR005 | uq | 0.03 | 10.0 | 11.0 | 10.0 | 13.0 |
| rawlog2_pearson_perexp_FDR005 | uqcombat | 0.03 | 9.0 | 7.0 | 9.0 | 13.0 |
| rawlog2_pearson_perexp_FDR005 | uqlog | 0.03 | 12.0 | 10.0 | 12.0 | 13.0 |
| uqcombat_pearson_perexp_FDR001 | raw | 0.02 | 4.0 | 7.0 | 4.0 | 10.0 |
| uqcombat_pearson_perexp_FDR001 | uq | 0.025 | 6.0 | 7.0 | 7.0 | 14.0 |
| uqcombat_pearson_perexp_FDR001 | uqcombat | 0.025 | 6.0 | 7.0 | 5.0 | 7.0 |
| uqcombat_pearson_perexp_FDR001 | uqlog | 0.025 | 11.0 | 9.0 | 11.0 | 14.0 |
| uqcombat_pearson_perexp_FDR005 | combatseq | 0.04 | 8.0 | 9.0 | 7.0 | 10.0 |
| uqcombat_pearson_perexp_FDR005 | raw | 0.02 | 5.0 | 6.0 | 7.0 | 10.0 |
| uqcombat_pearson_perexp_FDR005 | uq | 0.015 | 3.0 | 2.0 | 5.0 | 10.0 |
| uqcombat_pearson_perexp_FDR005 | uqcombat | 0.015 | 8.0 | 4.0 | 8.0 | 11.0 |
| uqcombat_pearson_perexp_FDR005 | uqlog | 0.015 | 12.0 | 10.0 | 12.0 | 14.0 |
| uqcombat_pearson_pooled_FDR001 | combatseq | 0.015 | 0.0 | 3.0 | 1.0 | 11.0 |
| uqcombat_pearson_pooled_FDR001 | raw | 0.02 | 11.0 | 9.0 | 14.0 | 15.0 |
| uqcombat_pearson_pooled_FDR001 | uq | 0.045 | 8.0 | 7.0 | 11.0 | 8.0 |
| uqcombat_pearson_pooled_FDR001 | uqcombat | 0.04 | 4.0 | 4.0 | 3.0 | 5.0 |
| uqcombat_pearson_pooled_FDR001 | uqlog | 0.035 | 10.0 | 10.0 | 10.0 | 10.0 |
| uqcombat_pearson_pooled_FDR005 | combatseq | 0.045 | 7.0 | 5.0 | 7.0 | 12.0 |
| uqcombat_pearson_pooled_FDR005 | raw | 0.02 | 12.0 | 7.0 | 12.0 | 14.0 |
| uqcombat_pearson_pooled_FDR005 | uq | 0.05 | 7.0 | 7.0 | 7.0 | 10.0 |
| uqcombat_pearson_pooled_FDR005 | uqcombat | 0.05 | 9.0 | 6.0 |  | 11.0 |
| uqcombat_pearson_pooled_FDR005 | uqlog | 0.05 | 4.0 | 4.0 |  | 6.0 |
| uqlog_pearson_pooled_FDR001 | combatseq | 0.025 | 7.0 | 6.0 |  | 9.0 |
| uqlog_pearson_pooled_FDR001 | raw | 0.02 | 5.0 | 10.0 |  | 7.0 |
| uqlog_pearson_pooled_FDR001 | uq | 0.04 | 9.0 | 8.0 |  |  |
| uqlog_pearson_pooled_FDR001 | uqcombat | 0.03 | 10.0 | 11.0 |  | 12.0 |
| uqlog_pearson_pooled_FDR001 | uqlog | 0.035 | 9.0 | 9.0 |  | 10.0 |
| uqlog_pearson_pooled_FDR005 | combatseq | 0.025 | 6.0 | 6.0 |  | 9.0 |
| uqlog_pearson_pooled_FDR005 | raw | 0.025 | 8.0 | 9.0 |  | 13.0 |
| uqlog_pearson_pooled_FDR005 | uq | 0.025 | 11.0 | 11.0 |  | 13.0 |
| uqlog_pearson_pooled_FDR005 | uqcombat | 0.025 | 12.0 | 11.0 |  |  |
| uqlog_pearson_pooled_FDR005 | uqlog | 0.025 | 4.0 | 7.0 |  | 6.0 |


## 5. Figure index — per-model connected networks

Each selected model has `<model_dir>/network_connected.png` (+ `solution_connected.bnet`, `solution_cytoscape.sif/.xml`).


| pkn | binmode | zeta | network_connected.png |
| --- | --- | --- | --- |
| combatseq_pearson_perexp_FDR001 | combatseq | 0.03 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseq_pearson_perexp_FDR001_BINcombatseq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.03_maxcl3_seed123456/network_connected.png |
| combatseq_pearson_perexp_FDR001 | raw | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseq_pearson_perexp_FDR001_BINraw/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| combatseq_pearson_perexp_FDR001 | uq | 0.015 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseq_pearson_perexp_FDR001_BINuq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.015_maxcl3_seed123456/network_connected.png |
| combatseq_pearson_perexp_FDR001 | uqcombat | 0.015 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseq_pearson_perexp_FDR001_BINuqcombat/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.015_maxcl3_seed123456/network_connected.png |
| combatseq_pearson_perexp_FDR001 | uqlog | 0.015 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseq_pearson_perexp_FDR001_BINuqlog/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.015_maxcl3_seed123456/network_connected.png |
| combatseq_pearson_perexp_FDR005 | combatseq | 0.01 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseq_pearson_perexp_FDR005_BINcombatseq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.01_maxcl3_seed123456/network_connected.png |
| combatseq_pearson_perexp_FDR005 | raw | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseq_pearson_perexp_FDR005_BINraw/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| combatseq_pearson_perexp_FDR005 | uq | 0.035 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseq_pearson_perexp_FDR005_BINuq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.035_maxcl3_seed123456/network_connected.png |
| combatseq_pearson_perexp_FDR005 | uqcombat | 0.03 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseq_pearson_perexp_FDR005_BINuqcombat/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.03_maxcl3_seed123456/network_connected.png |
| combatseq_pearson_perexp_FDR005 | uqlog | 0.03 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseq_pearson_perexp_FDR005_BINuqlog/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.03_maxcl3_seed123456/network_connected.png |
| combatseq_spearman_perexp_FDR001 | combatseq | 0.015 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseq_spearman_perexp_FDR001_BINcombatseq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.015_maxcl3_seed123456/network_connected.png |
| combatseq_spearman_perexp_FDR001 | raw | 0.015 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseq_spearman_perexp_FDR001_BINraw/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.015_maxcl3_seed123456/network_connected.png |
| combatseq_spearman_perexp_FDR001 | uq | 0.035 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseq_spearman_perexp_FDR001_BINuq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.035_maxcl3_seed123456/network_connected.png |
| combatseq_spearman_perexp_FDR001 | uqcombat | 0.04 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseq_spearman_perexp_FDR001_BINuqcombat/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.04_maxcl3_seed123456/network_connected.png |
| combatseq_spearman_perexp_FDR001 | uqlog | 0.035 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseq_spearman_perexp_FDR001_BINuqlog/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.035_maxcl3_seed123456/network_connected.png |
| combatseq_spearman_perexp_FDR005 | combatseq | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseq_spearman_perexp_FDR005_BINcombatseq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| combatseq_spearman_perexp_FDR005 | raw | 0.035 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseq_spearman_perexp_FDR005_BINraw/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.035_maxcl3_seed123456/network_connected.png |
| combatseq_spearman_perexp_FDR005 | uq | 0.035 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseq_spearman_perexp_FDR005_BINuq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.035_maxcl3_seed123456/network_connected.png |
| combatseq_spearman_perexp_FDR005 | uqcombat | 0.03 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseq_spearman_perexp_FDR005_BINuqcombat/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.03_maxcl3_seed123456/network_connected.png |
| combatseq_spearman_perexp_FDR005 | uqlog | 0.03 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseq_spearman_perexp_FDR005_BINuqlog/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.03_maxcl3_seed123456/network_connected.png |
| combatseqlog2_pearson_perexp_FDR001 | combatseq | 0.03 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseqlog2_pearson_perexp_FDR001_BINcombatseq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.03_maxcl3_seed123456/network_connected.png |
| combatseqlog2_pearson_perexp_FDR001 | raw | 0.02 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseqlog2_pearson_perexp_FDR001_BINraw/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.02_maxcl3_seed123456/network_connected.png |
| combatseqlog2_pearson_perexp_FDR001 | uq | 0.015 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseqlog2_pearson_perexp_FDR001_BINuq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.015_maxcl3_seed123456/network_connected.png |
| combatseqlog2_pearson_perexp_FDR001 | uqcombat | 0.015 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseqlog2_pearson_perexp_FDR001_BINuqcombat/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.015_maxcl3_seed123456/network_connected.png |
| combatseqlog2_pearson_perexp_FDR001 | uqlog | 0.015 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseqlog2_pearson_perexp_FDR001_BINuqlog/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.015_maxcl3_seed123456/network_connected.png |
| combatseqlog2_pearson_perexp_FDR005 | combatseq | 0.01 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseqlog2_pearson_perexp_FDR005_BINcombatseq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.01_maxcl3_seed123456/network_connected.png |
| combatseqlog2_pearson_perexp_FDR005 | raw | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseqlog2_pearson_perexp_FDR005_BINraw/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| combatseqlog2_pearson_perexp_FDR005 | uq | 0.035 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseqlog2_pearson_perexp_FDR005_BINuq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.035_maxcl3_seed123456/network_connected.png |
| combatseqlog2_pearson_perexp_FDR005 | uqcombat | 0.03 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseqlog2_pearson_perexp_FDR005_BINuqcombat/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.03_maxcl3_seed123456/network_connected.png |
| combatseqlog2_pearson_perexp_FDR005 | uqlog | 0.03 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_combatseqlog2_pearson_perexp_FDR005_BINuqlog/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.03_maxcl3_seed123456/network_connected.png |
| raw_pearson_perexp_FDR001 | combatseq | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_raw_pearson_perexp_FDR001_BINcombatseq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| raw_pearson_perexp_FDR001 | raw | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_raw_pearson_perexp_FDR001_BINraw/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| raw_pearson_perexp_FDR001 | uq | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_raw_pearson_perexp_FDR001_BINuq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| raw_pearson_perexp_FDR001 | uqcombat | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_raw_pearson_perexp_FDR001_BINuqcombat/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| raw_pearson_perexp_FDR001 | uqlog | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_raw_pearson_perexp_FDR001_BINuqlog/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| raw_pearson_perexp_FDR005 | combatseq | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_raw_pearson_perexp_FDR005_BINcombatseq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| raw_pearson_perexp_FDR005 | raw | 0.03 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_raw_pearson_perexp_FDR005_BINraw/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.03_maxcl3_seed123456/network_connected.png |
| raw_pearson_perexp_FDR005 | uq | 0.03 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_raw_pearson_perexp_FDR005_BINuq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.03_maxcl3_seed123456/network_connected.png |
| raw_pearson_perexp_FDR005 | uqcombat | 0.03 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_raw_pearson_perexp_FDR005_BINuqcombat/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.03_maxcl3_seed123456/network_connected.png |
| raw_pearson_perexp_FDR005 | uqlog | 0.03 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_raw_pearson_perexp_FDR005_BINuqlog/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.03_maxcl3_seed123456/network_connected.png |
| raw_spearman_perexp_FDR001 | combatseq | 0.02 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_raw_spearman_perexp_FDR001_BINcombatseq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.02_maxcl3_seed123456/network_connected.png |
| raw_spearman_perexp_FDR001 | raw | 0.02 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_raw_spearman_perexp_FDR001_BINraw/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.02_maxcl3_seed123456/network_connected.png |
| raw_spearman_perexp_FDR001 | uq | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_raw_spearman_perexp_FDR001_BINuq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| raw_spearman_perexp_FDR001 | uqcombat | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_raw_spearman_perexp_FDR001_BINuqcombat/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| raw_spearman_perexp_FDR001 | uqlog | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_raw_spearman_perexp_FDR001_BINuqlog/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| raw_spearman_perexp_FDR005 | combatseq | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_raw_spearman_perexp_FDR005_BINcombatseq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| raw_spearman_perexp_FDR005 | raw | 0.02 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_raw_spearman_perexp_FDR005_BINraw/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.02_maxcl3_seed123456/network_connected.png |
| raw_spearman_perexp_FDR005 | uq | 0.035 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_raw_spearman_perexp_FDR005_BINuq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.035_maxcl3_seed123456/network_connected.png |
| raw_spearman_perexp_FDR005 | uqcombat | 0.03 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_raw_spearman_perexp_FDR005_BINuqcombat/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.03_maxcl3_seed123456/network_connected.png |
| raw_spearman_perexp_FDR005 | uqlog | 0.03 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_raw_spearman_perexp_FDR005_BINuqlog/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.03_maxcl3_seed123456/network_connected.png |
| rawlog2_pearson_perexp_FDR001 | combatseq | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_rawlog2_pearson_perexp_FDR001_BINcombatseq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| rawlog2_pearson_perexp_FDR001 | raw | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_rawlog2_pearson_perexp_FDR001_BINraw/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| rawlog2_pearson_perexp_FDR001 | uq | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_rawlog2_pearson_perexp_FDR001_BINuq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| rawlog2_pearson_perexp_FDR001 | uqcombat | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_rawlog2_pearson_perexp_FDR001_BINuqcombat/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| rawlog2_pearson_perexp_FDR001 | uqlog | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_rawlog2_pearson_perexp_FDR001_BINuqlog/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| rawlog2_pearson_perexp_FDR005 | combatseq | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_rawlog2_pearson_perexp_FDR005_BINcombatseq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| rawlog2_pearson_perexp_FDR005 | raw | 0.03 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_rawlog2_pearson_perexp_FDR005_BINraw/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.03_maxcl3_seed123456/network_connected.png |
| rawlog2_pearson_perexp_FDR005 | uq | 0.03 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_rawlog2_pearson_perexp_FDR005_BINuq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.03_maxcl3_seed123456/network_connected.png |
| rawlog2_pearson_perexp_FDR005 | uqcombat | 0.03 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_rawlog2_pearson_perexp_FDR005_BINuqcombat/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.03_maxcl3_seed123456/network_connected.png |
| rawlog2_pearson_perexp_FDR005 | uqlog | 0.03 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_rawlog2_pearson_perexp_FDR005_BINuqlog/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.03_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_perexp_FDR001 | raw | 0.02 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqcombat_pearson_perexp_FDR001_BINraw/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.02_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_perexp_FDR001 | uq | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqcombat_pearson_perexp_FDR001_BINuq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_perexp_FDR001 | uqcombat | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqcombat_pearson_perexp_FDR001_BINuqcombat/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_perexp_FDR001 | uqlog | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqcombat_pearson_perexp_FDR001_BINuqlog/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_perexp_FDR005 | combatseq | 0.04 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqcombat_pearson_perexp_FDR005_BINcombatseq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.04_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_perexp_FDR005 | raw | 0.02 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqcombat_pearson_perexp_FDR005_BINraw/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.02_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_perexp_FDR005 | uq | 0.015 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqcombat_pearson_perexp_FDR005_BINuq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.015_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_perexp_FDR005 | uqcombat | 0.015 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqcombat_pearson_perexp_FDR005_BINuqcombat/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.015_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_perexp_FDR005 | uqlog | 0.015 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqcombat_pearson_perexp_FDR005_BINuqlog/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.015_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_pooled_FDR001 | combatseq | 0.015 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqcombat_pearson_pooled_FDR001_BINcombatseq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.015_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_pooled_FDR001 | raw | 0.02 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqcombat_pearson_pooled_FDR001_BINraw/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.02_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_pooled_FDR001 | uq | 0.045 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqcombat_pearson_pooled_FDR001_BINuq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_pooled_FDR001 | uqcombat | 0.04 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqcombat_pearson_pooled_FDR001_BINuqcombat/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.04_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_pooled_FDR001 | uqlog | 0.035 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqcombat_pearson_pooled_FDR001_BINuqlog/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.035_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_pooled_FDR005 | combatseq | 0.045 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqcombat_pearson_pooled_FDR005_BINcombatseq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.045_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_pooled_FDR005 | raw | 0.02 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqcombat_pearson_pooled_FDR005_BINraw/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.02_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_pooled_FDR005 | uq | 0.05 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqcombat_pearson_pooled_FDR005_BINuq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.05_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_pooled_FDR005 | uqcombat | 0.05 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqcombat_pearson_pooled_FDR005_BINuqcombat/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.05_maxcl3_seed123456/network_connected.png |
| uqcombat_pearson_pooled_FDR005 | uqlog | 0.05 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqcombat_pearson_pooled_FDR005_BINuqlog/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.05_maxcl3_seed123456/network_connected.png |
| uqlog_pearson_pooled_FDR001 | combatseq | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqlog_pearson_pooled_FDR001_BINcombatseq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| uqlog_pearson_pooled_FDR001 | raw | 0.02 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqlog_pearson_pooled_FDR001_BINraw/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.02_maxcl3_seed123456/network_connected.png |
| uqlog_pearson_pooled_FDR001 | uq | 0.04 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqlog_pearson_pooled_FDR001_BINuq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.04_maxcl3_seed123456/network_connected.png |
| uqlog_pearson_pooled_FDR001 | uqcombat | 0.03 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqlog_pearson_pooled_FDR001_BINuqcombat/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.03_maxcl3_seed123456/network_connected.png |
| uqlog_pearson_pooled_FDR001 | uqlog | 0.035 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqlog_pearson_pooled_FDR001_BINuqlog/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.035_maxcl3_seed123456/network_connected.png |
| uqlog_pearson_pooled_FDR005 | combatseq | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqlog_pearson_pooled_FDR005_BINcombatseq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| uqlog_pearson_pooled_FDR005 | raw | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqlog_pearson_pooled_FDR005_BINraw/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| uqlog_pearson_pooled_FDR005 | uq | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqlog_pearson_pooled_FDR005_BINuq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| uqlog_pearson_pooled_FDR005 | uqcombat | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqlog_pearson_pooled_FDR005_BINuqcombat/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |
| uqlog_pearson_pooled_FDR005 | uqlog | 0.025 | /projects/mending/Raul/Sweep_Podocyte/signfix_matrix/pod_uqlog_pearson_pooled_FDR005_BINuqlog/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/network_connected.png |


## 6. Provenance

- PKNs: `src/01_prior_network/build_all_pkns.py` (+ `data/PKN_MANIFEST.tsv`)

- Inference: `condor_sweep/signfix_matrix/*.json`; outcomes `report/SOLVABILITY_LONG.tsv`

- Select/polish/validate/report: `src/04_validation/{select_signfix_solutions,batch_polish_signfix,signfix_validate_launcher,signfix_validation_summary,build_signfix_report}.py`

- Validation truth: `data/podocyte_data/validation_data/Pert_genes_val_expanded.tsv`

