# PEC contrast head-to-head (engine=maboss, sample_count=10000, dedup=True)

Contrast set = 9 experiments scorable in all 3 networks. Strict split into specific vs `<nil>`.

| Network | Lenient | Strict | Specific | `<nil>` |
|---|---|---|---|---|
| PEC_raw_FDR005 | 5/9 | 5/9 | 5 | 0 |
| PEC_rawperexp_uqpooledpearson_FDR005_bin0.05 | 2/9 | 2/9 | 1 | 1 |
| PEC_combatseq_FDR005 | 1/9 | 1/9 | 1 | 0 |
