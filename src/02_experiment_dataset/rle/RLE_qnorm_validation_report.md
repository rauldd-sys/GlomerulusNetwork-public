# Validation of the per-experiment vs pooled quantile-normalization choice for binarization

*Relative Log Expression (RLE) diagnostic and binarization-sensitivity analysis — podocyte (ComBat-seq) and PEC (raw) datasets.*

---

## Methods

### Rationale

NORDic binarizes continuous expression with a fixed three-step transform
(`NORDic.UTILS.utils_state.binarize_experiments`, method `binary`):

1. quantile normalization across samples (`qnorm`, `axis=1`);
2. per-gene min–max rescaling to `[0, 1]`;
3. a threshold ζ ∈ [0, 0.5] mapping each value to {0, 1, NaN} (strict band: a
   value `< ζ → 0`, `> 1−ζ → 1`, otherwise undefined/NaN).

The two binarization modes exposed by the inference pipeline
(`src/glomerulus/orchestration.py`, `_binarize_per_exp` vs `_binarize_pooled`)
differ in *only one respect*: the matrix that step 1 sees. We therefore
validated the choice between them by isolating that single degree of freedom —
the grouping of the quantile-normalization reference — and measuring (i) its
effect on cross-sample distributional alignment (RLE) and (ii) its downstream
effect on the binarized matrix that is actually passed to inference.

### Datasets and inputs

The two arms used the exact count matrices their inference pipelines consume:

| Dataset | Input matrix | Experiments (samples) | Genes after all-zero filter |
|---|---|---|---|
| **Podocyte** | ComBat-seq counts (batch = experiment) | PARCC/VASN-KD (6), LATS2-OE (8), RARRES1-OE (6), GPR124-OE (6) — **26 samples** | 20,262–29,821 per experiment |
| **PEC** | Raw human-ortholog counts (no batch correction) | mouse EGFR-OE (6), rat TGFB1-OE (10) — **16 samples** | 14,312–14,508 per experiment |

Experiment membership and control/treated sample assignments were taken
verbatim from the pipeline configuration
(`experiments_config.json` → `combatseq_split`; `experiments_config_pec.json` →
`split`). The podocyte arm uses ComBat-seq counts because that is the corrected
matrix downstream of batch correction; the PEC arm uses raw counts because PEC
inference binarizes raw counts directly (batch is confounded with species, so
ComBat-seq is not applied as the default binarization input).

### Normalization variants

Each experiment's matrix was first restricted to its control+treated columns and
all-zero filtered (genes with zero counts across *that experiment's* samples
were dropped — the `min_mean_count = 0` step applied per experiment in both
pipeline modes). Three matrices were then derived, each reproducing a pipeline
state exactly:

- **Input (no qnorm)** — per-experiment matrices outer-joined; the starting
  point (ComBat-seq counts for podocyte, raw counts for PEC).
- **Per-experiment qnorm** — each experiment's block quantile-normalized among
  its own samples (the reference distribution is rebuilt inside each
  experiment), then outer-joined. Mirrors `_binarize_per_exp`.
- **Pooled qnorm** — all experiments outer-joined first, then quantile-normalized
  once over the full matrix (a single global reference distribution shared by
  every sample). Mirrors `_binarize_pooled`. Genes absent from an experiment
  remain NaN and are skipped by `qnorm` (ranked only within their non-NaN
  columns), so experiment-specific genes are normalized only where measured.

All quantile normalization used NORDic's wrapper
(`qnorm.quantile_normalize(df, axis=1)`), i.e. the identical call the inference
pipeline issues, guaranteeing faithfulness. For the podocyte arm a fourth
reference panel was added — raw counts before ComBat-seq (no qnorm, same 26
samples, loaded from `raw_counts_split/`) — to place the per-experiment/pooled
comparison in the context of the batch-correction step that precedes it.

### RLE diagnostic

Relative Log Expression (Gandolfo & Speed, 2018) was computed on each of the
three matrices. Values were log-transformed as `log2(x + 1)`; for each gene the
median across all samples was subtracted, and the per-gene residuals were
summarized per sample as box-and-whisker distributions:

```
RLE[g, s] = log2(x[g, s] + 1) − median_s' ( log2(x[g, s'] + 1) )
```

A dataset whose samples are mutually comparable yields every box centred on 0
with matched inter-quartile range; samples carrying residual batch structure
appear as boxes shifted off 0 and/or with divergent spread. As a scalar summary
we report the **per-sample median spread** = (max − min) of the per-sample RLE
medians across all samples in a dataset (lower = better cross-sample alignment).

### Binarization-sensitivity quantification

To measure the *downstream* consequence on the binary matrix, each experiment
was binarized with the full NORDic transform at two representative thresholds
(ζ = 0.05, loose; ζ = 0.25, strict) under both groupings — per-experiment
(binarize each experiment in isolation) and pooled (binarize the outer-joined
matrix once, then read back each experiment's columns). For each experiment we
report the **determinate-call rate** = fraction of (gene × sample) cells called
0 or 1 (i.e. not NaN). Because ζ is held fixed, any change in this rate is
attributable solely to the quantile-normalization grouping.

### Implementation

Analysis script:
`src/02_experiment_dataset/rle/rle_qnorm_comparison.py`. Software: Python 3.10,
NORDic 2.7.1, `qnorm` 0.9.0, pandas, NumPy, matplotlib 3.10.9. Figures rendered
at 150 dpi; the determinate-rate table is written to
`src/02_experiment_dataset/rle/plots/binarization_determinate_rates.csv`.

---

## Results

### Cross-sample distributional alignment (RLE)

**Figure 1 — Podocyte (ComBat-seq).**
`src/02_experiment_dataset/rle/plots/rle_qnorm_podocyte.png`

![RLE — podocyte](plots/rle_qnorm_podocyte.png)

*Per-sample RLE distributions for the podocyte data across four states: raw
counts before ComBat-seq (top), ComBat-seq counts with no qnorm (the
batch-corrected binarization input), per-experiment qnorm, and pooled qnorm
(bottom). Boxes coloured by experiment; dashed red line marks RLE = 0;
per-sample median spread annotated per panel.*

The raw counts showed a per-sample median spread of **0.96** log2 units; after
ComBat-seq the spread was **1.00**, i.e. essentially unchanged on this summary
statistic. ComBat-seq harmonizes per-gene mean and dispersion within each batch
rather than the global per-sample median, so the between-experiment offsets that
this metric captures (visible as block-level shifts against the global gene
median) persist — though within-experiment box-to-box consistency is visibly
tighter than in the raw panel. **Per-experiment qnorm produced the tightest
cross-sample
alignment (spread 0.62)**: every experiment's samples collapse to a uniform
within-experiment distribution, leaving only modest between-experiment steps.
**Pooled qnorm did not improve on this (spread 0.80)** and visibly disturbed the
within-experiment uniformity — most pronounced for GPR124. ComBat-seq has
already removed inter-experiment batch structure, so a global pooled reference
offers no additional alignment; instead it re-references the genes shared across
experiments onto a common distribution that does not match each experiment's
internal structure.

**Figure 2 — PEC (raw).**
`src/02_experiment_dataset/rle/plots/rle_qnorm_pec.png`

![RLE — PEC](plots/rle_qnorm_pec.png)

*As Figure 1, for the PEC raw-count matrix (mouse EGFR-OE, rat TGFB1-OE).*

The uncorrected PEC matrix showed a per-sample median spread of **0.40**, with
the two species differing markedly in dynamic range (the mouse arm has a much
wider RLE spread than the rat arm). Both quantile-normalization groupings
tightened cross-sample alignment substantially — **per-experiment qnorm to 0.14
and pooled qnorm to 0.18** — with per-experiment again marginally tighter. The
persistent IQR difference between species reflects genuinely different
expression spreads that neither grouping forces into agreement.

### Binarization output sensitivity

At a fixed threshold, switching the quantile-normalization grouping changed the
binarized matrix substantially for the podocyte data and only marginally for
PEC:

| Dataset | Experiment | ζ | Per-exp determinate % | Pooled determinate % | Δ (pp) |
|---|---|---|---|---|---|
| Podocyte | PARCC | 0.05 | 50.3 | 35.6 | −14.7 |
| Podocyte | LATS2 | 0.05 | 39.6 | 25.2 | −14.5 |
| Podocyte | RARRES1_OE | 0.05 | 49.4 | 32.0 | −17.4 |
| Podocyte | GPR124 | 0.05 | 45.3 | **71.5** | **+26.2** |
| Podocyte | PARCC | 0.25 | 71.8 | 50.1 | −21.7 |
| Podocyte | LATS2 | 0.25 | 64.4 | 48.8 | −15.6 |
| Podocyte | RARRES1_OE | 0.25 | 71.1 | 59.3 | −11.8 |
| Podocyte | GPR124 | 0.25 | 67.5 | 86.3 | +18.8 |
| PEC | EGFR_OE | 0.05 | 42.7 | 38.5 | −4.2 |
| PEC | TGFB1_OE | 0.05 | 31.1 | 28.6 | −2.5 |
| PEC | EGFR_OE | 0.25 | 68.9 | 71.0 | +2.0 |
| PEC | TGFB1_OE | 0.25 | 59.0 | 60.6 | +1.6 |

For the podocyte data, pooling shifted determinate-call rates by **up to 26
percentage points** at fixed ζ (GPR124, ζ = 0.05): three experiments lost
determinate calls (−12 to −22 pp) while GPR124 gained heavily. For PEC, the same
switch moved rates by only **±2–4 pp**.

### Mechanism and interpretation

The threshold ζ is identical in both modes; what moves is the position of each
gene's samples relative to the fixed ζ band. Per-gene min–max maps a gene's
quantile-normalized values to `[0, 1]`; the absolute scale of the reference
distribution cancels, but its **relative quantile spacing does not**. Pooled and
per-experiment qnorm impose different reference distributions, hence different
spacings, hence different post-min–max positions and different {0, 1, NaN} calls
at the same ζ — the 26-pp swing above is a direct measurement of this effect.

The effect is confined to genes **shared across experiments**. Under the
outer-join, a gene measured in only one experiment retains NaN elsewhere and is
normalized over the same samples in either mode; only shared genes are
re-referenced when pooling. This explains the dataset contrast: the podocyte
experiments share most of their gene complement, so pooling re-references many
genes and substantially perturbs their calls (notably GPR124, whose
distribution diverges from the others); the PEC experiments are a near-disjoint
mouse/rat ortholog union, leaving few shared genes for pooling to affect.

### Conclusion

Across both datasets, per-experiment quantile normalization gave the tighter
cross-sample RLE alignment and avoided the large, distribution-driven shifts in
binarized calls that pooling introduced on the podocyte data. Pooling conferred
no batch-alignment benefit: the podocyte matrix is already batch-corrected by
ComBat-seq, and the PEC experiments are species-disjoint. Per-experiment
binarization is therefore retained as the default, consistent with avoiding
cross-experiment rank contamination of the binarized signatures fed to NORDic.
