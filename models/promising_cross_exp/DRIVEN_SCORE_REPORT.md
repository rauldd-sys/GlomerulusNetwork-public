# The driven-connectivity validation score — full reference

*Complete documentation of the structural-causal validation score (2026-06-22): rationale,
definitions, computation, results, use as a model-selection criterion, limitations, and how to
advance it. Computed for every selected model (98 POD / 100 PEC) plus the four proposed pipelines
across all solved thresholds, from existing artefacts, no re-inference.*

---

## 1. Rationale

The lenient pass (the model's dominant terminal phenotype matching the expected one) credits a model
whenever the readout ends at its expected value, regardless of cause. A pass is causal evidence for the
inferred regulation only if the perturbed gene can actually reach the readout in the network. This is
acute in podocytes, where the all-off state is a dominant terminal (44.6% of trajectories) and most
passes are nil-expected default-state alignments; it is milder in PEC (all-off 18.8%). The driven score
credits a pass only when the network structurally permits the perturbation to drive the readout, which
turns validation from a presence/absence check into a positive selection criterion.

## 2. Definitions and computation

For each model the reconnected influence network (`solution_connected.bnet`, parsed as a directed graph
of regulator to target edges) and the per-experiment MaBoSS table
(`validation/connected/folded/res_maboss.tsv`, giving the perturbed gene, the readouts and the pass/fail)
are read. An experiment is **scorable** when the perturbed gene and at least one readout are present.
Three nested conditions are then evaluated per scorable experiment:

- **same-component** — perturbed gene and at least one readout in the same weakly-connected component
  (an undirected link exists; necessary but weak);
- **directed-path** (the *testable* count) — at least one readout is reachable from the perturbed gene
  by a directed path, so the network can in principle propagate the perturbation to the readout;
- **driven-pass** — directed-path holds *and* the experiment passes.

Three scores per model:
- **yield** = driven-pass / scorable (fraction of the panel that is causally validated; the headline);
- **precision** = driven-pass / directed-path (when the network can drive, how often it does; reported
  only where directed-path >= 3, since smaller denominators are unstable);
- **wiring** = directed-path / scorable (how often the perturbation is even wired to its readout).

Computed in Python with networkx (weakly-connected components, directed descendants). Scripts:
`driven_connectivity.py` (four pipelines across all solved zeta), `driven_score.py` (all selected
models, adds gene accuracy), `driven_score_figure.py`, `driven_zeta_heatmap.py`,
`v_threshold_fragility.py`. Outputs: `DRIVEN_CONNECTIVITY.tsv`, `DRIVEN_SCORE.tsv`,
`DRIVEN_SCORE_RANKED.tsv`. Figures: `fig_driven_score.png`, `fig_driven_yield_POD.png`,
`fig_V_fragility_POD.png`.

## 3. Results

### 3.1 Distribution (the score is sparse and cell-asymmetric)
Across 98 podocyte and 100 PEC selected models:
- **Podocyte:** scorable median 23, same-component median 8, **directed-path (testable) median 2**
  (mean 2.08; 18/98 have none), **driven-pass median 0** (58/98 drive nothing; 22 at 1, 12 at 2, 4 at 3,
  one at 4, one at 5; mean 0.68).
- **PEC:** **driven-pass maxes at 1** (79/100 zero, 21 at one); directed-path median 1.

So the causal signal is thin everywhere and absent above a single pass in PEC.

### 3.2 Champions by criterion (the carried/lenient pick is not the causal pick)
| cell | criterion | model | zeta | lenient | driven | yield | gene-acc |
|------|-----------|-------|------|---------|--------|-------|----------|
| POD | carried/representative | ComBat-seq x ComBat-seq | 0.025 | 9 | **0** | 0.00 | 0.79 |
| POD | top lenient (pipelines) | P3 (UQ+ComBat x uq) | 0.02 | **15** | 1 | 0.03 | 0.77 |
| POD | top driven (pipelines) | V (UQ pooled-Pearson x uq) | 0.045 | 9 | 4 | 0.15 | 0.67 |
| POD | **top driven (anywhere)** | **uqcombat-Spearman-FDR001 x raw** | 0.02 | ~ | **5** | **0.25** | 0.76 |
| PEC | carried | raw-Spearman x raw | 0.015 | 4 | 1 | 0.09 | 0.57 |
| PEC | top lenient (pipelines) | P1 (raw x raw) | 0.01 | 6 | **0** | 0.00 | -- |
| PEC | top driven (anywhere) | (21-way tie at 1) | -- | -- | 1 | <=0.13 | -- |

The carried podocyte model drives **0**, the lenient leader drives **1**, and the causal leader drives
**5** — selecting on driven gives a genuinely different, better-supported model.

### 3.3 The driven score is independent of the lenient score
Across all models the Spearman correlation between the lenient pass rate and the driven yield is
**+0.08 (p=0.29)** — effectively zero. The lenient leaders are not the driven leaders, because the
lenient count is largely nil-expected default-state alignment, which the driven score removes.

### 3.4 The driven score is not a threshold artefact
The score is not collinear with the binarisation threshold: POD Spearman(zeta, driven-pass) = -0.13
(p=0.55), (zeta, yield) = -0.12 (p=0.60); PEC weakly negative ((zeta, directed-path) = -0.42, p=0.002).
Unlike the binarisation-to-DESeq2 concordance, which rises with zeta, the driven score is a genuine
model property, not a function of how high a threshold the model solves at.

### 3.5 Gene accuracy does not co-rank with driven
The driven leader (uqcombat-Spearman-FDR001 x raw) has a middling gene accuracy 0.76; the gene-accuracy
leader among the high-driven models is a different model (combatseqlog2-Pearson-FDR005 x raw, 0.84, but
only 3 driven). No single model tops both.

### 3.6 The driven winner is fragile across the threshold
For pipeline V in podocytes the driven count is spiky across zeta (0,1,0,0,0,3,0,**4**,0) while the edge
count stays roughly constant (874-1004). The driven peaks (zeta0.035 -> 3, zeta0.045 -> 4) coincide with
the two largest giant components (255, 314), but zeta0.030 has a giant of 297 and **0** driven, so a
large connected core is necessary-ish but not sufficient. The winner at zeta0.045 collapses to 0 at
zeta0.05 (giant 314 -> 169), and the two solutions share only ~10% of their edges.

### 3.7 Best-driven models converge only weakly
The two highest-driven podocyte models that come from **different pipelines** (uqcombat-Spearman-FDR001 x
raw, 5 driven; V x uq at zeta0.045, 4 driven) share **edge Jaccard 0.04, node Jaccard 0.35**. The two
highest-driven models overall share the **same PKN** (raw vs uq binarisation) and overlap more (edge
Jaccard 0.19, node Jaccard 0.49). So there is no common driven backbone across pipelines; convergence is
only partial even within a PKN family.

## 4. Use as a model-selection criterion

The score is meant for **selection, not significance** — it is a positive criterion for choosing the
most causally-supported model, not a test that returns a p-value. A mixed model on the driven outcome is
**not** appropriate: it is too sparse (median 0, PEC <=1) to fit, and it would re-pose the null question.
The selection is the conclusion.

Recommendations:
- **Podocyte — most promising: `uqcombat-Spearman-perexp-FDR001 x raw, zeta0.02`** (5 driven passes, 25%
  causal yield, 76% gene accuracy). Within the four proposed pipelines the best is **V (UQ pooled-Pearson)
  at zeta0.045** (4 driven). Either is a defensible, causally-validated choice; the carried ComBat-seq
  model is not (0 driven).
- **PEC — no causal winner.** No model drives more than one readout, so PEC cannot be selected on
  validation; carry the canonical raw-Spearman model and state plainly that PEC's causal validation
  signal is absent (the two-experiment cross-species panel is the limit, not the method).

## 5. Limitations

1. **Sparse signal.** Driven-pass median is 0 (POD) and PEC maxes at 1, so per-model values rest on few
   experiments; the robust evidence is the across-model distribution and ranking, not a single ratio.
2. **Small testable denominator.** Directed-path median is 2 (POD) / 1 (PEC), so precision ratios are
   unstable and are only reported at directed-path >= 3.
3. **Directed-path is necessary, not sufficient.** A long or indirect path need not transmit the
   perturbation under the Boolean dynamics; the driven-pass adds the dynamical check, but the
   directed-path count over-states drivable experiments.
4. **MaBoSS sampling.** The underlying pass carries a +-1 to 2 variation, non-negligible at these counts.
5. **"Anywhere" coverage.** Only the selected threshold was scored for the thirteen non-pipeline priors;
   the all-threshold scan exists only for the four proposed pipelines, so a higher-driven configuration
   could in principle exist at a non-selected threshold of another prior.
6. **Fragility.** The driven winner is threshold-sensitive (Section 3.6), so the selected model should be
   reported as the most promising of a thin field, not as a robustly validated network.

## 6. How to advance the metric

- Validate the full grid (all solved PKN x binarisation x zeta) so "anywhere" is complete, removing
  limitation 5; the solutions already exist, only the per-model MaBoSS validation would re-run.
- Acquire more, perturbation-driven validation experiments (ideally where the perturbed gene is wired to
  its readout in the prior), which is the only lever that lifts the testable denominator and would let
  the precision score and a power analysis become meaningful.
- Report the chosen model with its driven-pass count and yield as the selection statistic, alongside the
  fragility caveat, rather than any significance claim.

## 7. Artefacts
`DRIVEN_SCORE.tsv`, `DRIVEN_SCORE_RANKED.tsv`, `DRIVEN_CONNECTIVITY.tsv` (data);
`driven_connectivity.py`, `driven_score.py`, `driven_score_figure.py`, `driven_zeta_heatmap.py`,
`v_threshold_fragility.py` (code); `fig_driven_score.png`, `fig_driven_yield_POD.png`,
`fig_V_fragility_POD.png` (figures). All under `models/promising_cross_exp/` and `src/04_validation/`.
