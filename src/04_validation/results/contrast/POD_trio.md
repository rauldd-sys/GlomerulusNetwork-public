# POD contrast head-to-head (engine=maboss, sample_count=10000, dedup=True)

Contrast set = 14 experiments scorable in all 3 networks. Strict split into specific vs `<nil>`.

| Network | Lenient | Strict | Specific | `<nil>` |
|---|---|---|---|---|
| Podocyte_combatseq_FDR005_bin0.02 | 10/14 | 9/14 | 1 | 8 |
| POD_raw_uqpooledpearson_FDR005_bin0.02 | 8/14 | 6/14 | 2 | 4 |
| Podocyte_raw_FDR005 | 7/14 | 7/14 | 1 | 6 |
