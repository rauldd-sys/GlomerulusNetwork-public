# Promising-trio contrast head-to-head (connected, expanded set, MaBoSS 10000)

De-duplicated (exact pert+readout dups removed), strict passes split into
specific vs `<nil>` silencing, plus the testable-in-all-trio subset.

## POD trio — 14-experiment contrast (scorable in all 3); no exact dups; testable-in-all-3 = 0
| network | contrast strict | specific | `<nil>` |
|---|---|---|---|
| Podocyte_combatseq_FDR005_bin0.02 | 9/14 | 1 | 8 |
| POD_raw_uqpooledpearson_FDR005_bin0.02 | 6/14 | 2 | 4 |
| Podocyte_raw_FDR005 | 7/14 | 1 | 6 |

Read: combatseq's 9/14 is almost all `<nil>` silencing (8/9). By **specific** passes,
**raw+UQpooledPearson 0.02 leads (2)**.

## PEC trio — 9-experiment contrast (scorable in all 3); no exact dups; testable-in-all-3 = 0
| network | contrast strict | specific | `<nil>` |
|---|---|---|---|
| PEC_raw_FDR005 | 5/9 | 5 | 0 |
| PEC_rawperexp_uqpooledpearson_FDR005_bin0.05 | 2/9 | 1 | 1 |
| PEC_combatseq_FDR005 | 1/9 | 1 | 0 |

Read: **PEC_raw_FDR005 decisively best — 5/9, all specific, 0 `<nil>`.**

