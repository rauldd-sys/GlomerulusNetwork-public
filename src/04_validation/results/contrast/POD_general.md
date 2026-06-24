# POD contrast head-to-head (engine=maboss, sample_count=10000, dedup=True)

Contrast set = 6 experiments scorable in all 8 networks. Strict split into specific vs `<nil>`.

| Network | Lenient | Strict | Specific | `<nil>` |
|---|---|---|---|---|
| POD_combatseq_uqpooledpearson_FDR005_bin0.04 | 0/6 | 0/6 | 0 | 0 |
| POD_raw_uqpooledpearson_FDR005_bin0.02 | 2/6 | 1/6 | 1 | 0 |
| POD_uqcombat_pooled_pearson_FDR005_bin0.02 | 1/6 | 1/6 | 0 | 1 |
| POD_uqcombat_pooled_pearson_FDR005_bin0.05 | 0/6 | 0/6 | 0 | 0 |
| Podocyte_combatseq_FDR005 | 0/6 | 0/6 | 0 | 0 |
| Podocyte_combatseq_FDR005_bin0.02 | 2/6 | 1/6 | 0 | 1 |
| Podocyte_raw_FDR005 | 1/6 | 1/6 | 1 | 0 |
| Podocyte_raw_FDR010 | 2/6 | 2/6 | 2 | 0 |
