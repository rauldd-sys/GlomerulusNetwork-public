# Why a mixed model (GLMM) for the validation analysis

*A short, self-contained justification of the statistical model used to compare inferred Boolean
networks. Two simple tests; no advanced machinery required.*

---

## 1. The setup, in plain words

Each inferred Boolean network ("**model**") is checked against a panel of published
perturbation→readout **experiments**. For every (model, experiment) pair the model either
reproduces the experiment or not — a yes/no outcome we call **pass/fail**.

| | observations (pass/fail) | models | experiments | overall pass rate |
|---|---|---|---|---|
| Podocyte (POD) | 2,049 | 89 | 31 | 0.39 |
| PEC | 1,048 | 90 | 14 | 0.29 |

Two features of this table decide the statistics:

1. **The outcome is binary** (pass/fail). The natural regression for a yes/no outcome is
   **logistic regression** — this is the "generalized" part (**G**) of a GLMM.
2. **The data are grouped / repeated.** Every model is tested on the *same* experiments, and every
   experiment is reused across *all* models. So two pass/fail results from the same experiment are
   **not independent** — if an experiment is intrinsically hard, *every* model tends to fail it.

Ordinary regression assumes every observation is independent. Feature (2) breaks that assumption.
The standard remedy taught for grouped/repeated data is to add a **random effect** for the grouping
factor — this is the "mixed model" part (**MM**). The result is a **G**eneralized **L**inear
**M**ixed **M**odel:

```
pass/fail  ~  1  +  (1 | experiment)  +  (1 | model)
                     └── random effect ──┘
```

The two tests below show, simply, that this random-effects structure is **necessary** (Test 1) and
**statistically warranted** (Test 2).

---

## 2. Test 1 — The data are clearly grouped (intraclass correlation, ICC)

### Methodology (what the ICC is)

Take all the pass/fail results and group them by experiment. The **intraclass correlation (ICC)**
is the fraction of the *total* variation in the outcome that is explained by differences *between
groups* alone:

- **ICC = 0** → the grouping explains nothing; observations behave as if independent (ordinary
  regression is fine).
- **ICC near 1** → almost all the variation is between groups; ignoring the grouping would be a
  serious error.

We fit the mixed model with the R package **`lme4`** (`glmer`, logistic family) and read off the
ICC for each grouping factor (`experiment` and `model`).

### Results (factual)

![Figure 1](fig1_grouping.png)

***Figure 1.*** *(A) Pass rate of each experiment (fraction of models that pass it), sorted; values
range from near 0 to ~87% (POD) and ~82% (PEC), showing large between-experiment variation. (B)
Variance partition of the pass/fail outcome on the logistic scale: the experiment grouping accounts
for 30% (POD) / 39% (PEC) of the total variation — this share is the intraclass correlation — versus
≤1% for the model grouping.*

**Figure 1A** shows, directly from the data, that experiments differ enormously in how often models
pass them — from near 0% to ~87% (POD) and ~82% (PEC). **Figure 1B** turns this into the variance
breakdown:

| Source of variation | POD | PEC |
|---|---|---|
| **Between experiments** | **30%** | **39%** |
| Between models | 1% | 0% |
| Residual (within) | 69% | 61% |

So roughly **a third of whether a prediction passes is explained purely by *which experiment* it is
tested on** — completely independent of which network produced the prediction.

### Discussion — the justification

An ICC of 0.30–0.39 is large. Because so much variation is between experiments, the pass/fail
results are strongly correlated within an experiment and are **not independent**. Fitting an ordinary
logistic regression here would violate its core assumption and report standard errors and p-values
that are too optimistic (it would act as if there are far more independent data points than really
exist). **A random effect for experiment is therefore required**, which is exactly what a GLMM
provides.

A second, useful fact falls out of the same table: the *model* grouping explains only ~1% (POD) and
~0% (PEC). So the grouping that matters — the one the random effect is needed for — is **experiment**,
not model.

---

## 3. Test 2 — Adding the grouping greatly improves the model (AIC + likelihood-ratio test)

### Methodology (two standard yardsticks)

Test 1 shows the grouping *should* matter. Test 2 confirms formally that putting it in the model
*does* matter, using two textbook tools for comparing nested models:

- **AIC** — a score that rewards good fit and penalizes extra complexity. **Lower is better.** A
  large drop when you add a term means the term genuinely earns its place.
- **Likelihood-ratio test (LRT)** — a hypothesis test: *does adding the grouping improve the fit
  more than chance would?* A small p-value says yes.

We compare three models: ordinary logistic regression (no grouping) → add the experiment grouping →
also add the model grouping.

### Results (factual)

![Figure 2](fig2_modelfit.png)

***Figure 2.*** *AIC of three nested models (lower = better fit). Adding the experiment grouping
lowers AIC by 443 (Podocyte) and 251 (PEC); the likelihood-ratio test for this term is highly
significant (χ² = 448 and 253, p < 0.001). Adding a model grouping on top changes AIC by ≤ 2.*

| Model | AIC (POD) | AIC (PEC) |
|---|---|---|
| Ordinary regression (no grouping) | 2,738 | 1,259 |
| **+ experiment grouping** | **2,294** | **1,008** |
| + experiment + model grouping | 2,294 | 1,010 |

Adding the experiment grouping drops the AIC by **443** (POD) and **251** (PEC) — very large
improvements — and the likelihood-ratio test is overwhelmingly significant (**χ² = 448 and 253,
p < 0.001**). Adding the *model* grouping on top changes the AIC by ≤2 (no improvement).

### Discussion — the justification

A drop of hundreds of AIC points, with p < 0.001, is far beyond what chance could produce: the
experiment grouping is real and the mixed model is **statistically warranted**, not just intuitively
appealing. The flat third bar reinforces Test 1's secondary finding — the grouping the model needs
is experiment; a model grouping adds essentially nothing.

---

## 4. Conclusion

Both tests point the same way:

- **Test 1 (ICC ≈ 0.30–0.39):** ~a third of the variation is between experiments, so the data are
  grouped and ordinary regression's independence assumption fails.
- **Test 2 (AIC drop 251–443, LRT p < 0.001):** formally, adding the experiment grouping improves
  the model dramatically.

Together they justify the use of a **generalized linear mixed model** — logistic regression (for the
binary pass/fail outcome) **with a random effect for experiment** (for the grouped, non-independent
data). This is the simplest model that respects the structure of the validation data.

---

## Methods note (reproducibility)

Fitted in **R 4.1.2** with **`lme4`** (`glmer`, `family = binomial`, `bobyqa` optimizer). ICC =
(group variance) / (total variance), with the logistic residual variance set to the standard
π²/3 ≈ 3.29. Data: `Sweep_{Podocyte,PEC}/signfix_matrix/longtable_{pod,pec}.csv` (one row per
model × experiment, `passed = 1` if the dominant simulated phenotype matches the expected one).
Scripts: `src/04_validation/glmm_justification_figures.R` (figures), `glmer_validation.R` (fit).
*Additional, more technical diagnostics (simulation-based residual checks and a boundary-corrected
version of the significance test) were also run and agree with the two tests above; they are kept in
the supplementary scripts to avoid burdening the main text.*
