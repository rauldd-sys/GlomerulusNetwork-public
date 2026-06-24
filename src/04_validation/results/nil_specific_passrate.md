## Validation pass rate by expected-phenotype type (nil / all-off vs specific)

Canonical selected models per cell; connected constant-folded networks; MaBoSS (sample_count=20000, seed=123456). One test = one (model, experiment). Rate = passes / scorable tests of that expected type.

| Cell | Models | Scorable tests | Expected type | n | Lenient pass | Strict pass |
|---|---|---|---|---|---|---|
| PEC | 100/100 | 1170 | nil (all-off) | 525 | 0.213 (112/525) | 0.190 (100/525) |
| PEC |  |  | specific | 645 | 0.336 (217/645) | 0.322 (208/645) |
| POD | 98/99 | 2271 | nil (all-off) | 1160 | 0.547 (634/1160) | 0.518 (601/1160) |
| POD |  |  | specific | 1111 | 0.224 (249/1111) | 0.180 (200/1111) |

### Diagnostics

| Cell | nil share of expected | all-off dominant | nil share of strict passes |
|---|---|---|---|
| PEC | 0.449 | 0.188 (220/1170) | 0.325 (100/308) |
| POD | 0.511 | 0.446 (1012/2271) | 0.750 (601/801) |
