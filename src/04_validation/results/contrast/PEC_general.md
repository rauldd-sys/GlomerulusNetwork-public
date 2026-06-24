# PEC contrast head-to-head (engine=maboss, sample_count=10000, dedup=True)

Contrast set = 6 experiments scorable in all 6 networks. Strict split into specific vs `<nil>`.

| Network | Lenient | Strict | Specific | `<nil>` |
|---|---|---|---|---|
| PEC_combatseq_FDR005 | 1/6 | 1/6 | 1 | 0 |
| PEC_raw_FDR005 | 2/6 | 2/6 | 2 | 0 |
| PEC_raw_FDR010 | 1/6 | 1/6 | 0 | 1 |
| PEC_rawperexp_uqpooledpearson_FDR005_bin0.05 | 1/6 | 1/6 | 0 | 1 |
| PEC_uqcombat_pearson_FDR005_bin0.03 | 2/6 | 2/6 | 2 | 0 |
| PEC_uqcombat_pooled_pearson_FDR005_bin0.03 | 2/6 | 2/6 | 0 | 2 |
