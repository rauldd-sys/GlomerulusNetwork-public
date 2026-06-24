# Boolean regulatory-network inference for FSGS podocytes and PEC: inference, validation, and model selection

*Cell types: podocyte (POD, 4-experiment combo) and parietal epithelial cells (PEC, 2-experiment cross-species combo). Inference: NORDic → BONESIS (ASP). Validation: MaBoSS (asynchronous), N = 20 000 trajectories. Headline correlation metric: Spearman; the Pearson-inclusive sweep is retained as the reproduction record.*

> **The thread of this report.** The input data is small and confounded enough that the literature validation panel **cannot grade individual models**. We therefore do not crown a winner — we characterise the pipeline honestly and anchor every preprocessing choice to a reference **independent of the Boolean solving**. §1 sets up the data and the prior network; §2 reports what inference produces (and why no configuration is statistically singular); §3 shows why the validation instrument cannot rank; §4 makes each preprocessing decision on an external anchor (DESeq2 direction, metric equivalence, sign-resolution sensitivity, coregulation overlap); §5 states what we can and cannot claim.

---

## 1. Methodology

### 1.1 The data, and why it bounds everything downstream

POD draws on **four perturbation studies** (VASN_KD, LATS2_OE, RARRES1_OE, GPR124_OE), each with **n = 6–8 samples**; PEC on **two cross-species studies** (mouse EGFR_OE, rat TGFB1_OE). Two facts frame the entire analysis:

- **Tiny per-experiment n (6–8).** Every correlation, binarization and constraint is estimated from a handful of samples — far inside the small-sample regime.
- **Batch is confounded with perturbation.** One study = one perturbed gene, so a "batch" axis can never be cleanly separated from the biology of interest. For POD this is *mostly technical*: the four studies use (technically) the **same immortalised human podocyte line** at different passages/labs, so between-study variation is predominantly technical and batch correction is defensible *in principle*. For PEC it is *biological*: the two experiments are different species, so between-experiment variation includes real signal even after ortholog mapping.

These two facts recur as the explanation for nearly every result below: they are why solvability cannot discriminate (§2.1), why the validation panel cannot rank (§3.3), and why preprocessing choices must be anchored externally (§4).

### 1.2 Prior knowledge network (PKN) and the provenance of its signs

The candidate network is **not** a generic STRING graph: it is a disease-curated subnetwork — **FSGS meta-DEGs + perturbation/readout genes + STRING bridge genes**, with directed/signed edges supplied by STRING (combined score ≥ 0.5). Provenance, with the signed/directed accounting at each stage:

| Podocyte PKN | Nodes | Edges | Signed | Directed |
|---|--:|--:|--:|--:|
| Original (miRNA + TF) | 5 920 | 186 745 | — | — |
| Meta-DEG network (miRNA-filtered) | 2 859 | 39 495 | 0 | 0 |
| Enriched (STRING v11.0) | 2 859 | 39 495 | 2 507 | 997 |
| Source (+PVR) | 2 914 | 43 460 | 2 507 | 997 |
| Raw, FDR005 | 2 301 | 12 956 | 12 956 | 12 956 |
| Raw, FDR010 | 2 418 | 15 183 | 15 183 | 15 183 |
| ComBat-seq, FDR005 | 1 843 | 6 007 | 6 007 | 6 007 |

Onto the Source backbone we apply a **per-experiment co-expression filter**:

1. **STRING gate** — keep edges with STRING combined score ≥ 0.5 (hard biological gate).
2. **Per-experiment correlation** — within each experiment, **Spearman** ρ (≥ 5 paired samples). Spearman is the headline metric because each experiment has only n = 6–8 samples, inside the regime where rank correlation is preferred over Pearson for RNA-seq co-expression (Vandenbon 2022, *PLOS ONE*, "<30 samples ⇒ Spearman"). The two metrics are shown equivalent here (§4.2).
3. **Aggregate across experiments by Fisher's method** — combined p = χ²(−2 Σ ln pᵢ, df = 2k); ρ = sample-size-weighted mean. Per-experiment (*not* pooled), so a cross-study/cross-species batch axis cannot dominate a single pooled correlation.
4. **BH-FDR** on the combined p (α = 0.05; the reproduction sweep also carries α = 0.01, shown to barely change the solved set, §2.1), then **rescue** of perturbation/readout genes, **score = |ρ| × STRING**, and resolution of ambiguous STRING signs (sign = 2 → ±1 by the empirical sign of the combined ρ, "signfix").

**Sign provenance — stated honestly (and quantified in §2.3).** STRING contributes the topology, the gate, and **2 507 curated signs (≈ 6 % of the 43 460 Source edges)**; the meta-DEG network carried *zero* signs. The remaining ≈ 94 % of candidate edges are sign-ambiguous (sign = 2) and are signed by the correlation step. The consequence — that the network's activation/inhibition *logic* is predominantly data-derived rather than curated, and skews to activation — is a real limitation we measure in §2.3 and stress-test in §4.3, rather than hide.

### 1.3 Experiment binarization

Continuous counts → binary state signatures {0, 1, NaN} via two paths:

- **qnorm path** (`raw`, `combatseq`): NORDic `binarize_experiments` per experiment — quantile-normalise across samples → per-gene min–max → ζ-threshold (strict band: < ζ → 0, > 1−ζ → 1, else NaN).
- **no-qnorm path** (`uq`): `binarize_no_qnorm` — per-gene min–max → ζ-threshold on the already-normalised UQ matrix.

The threshold ζ is a **determinacy dial**: determinacy rises monotonically with ζ (ζ → 0 ⇒ all-NaN; ζ → 0.5 ⇒ all-determinate). Low ζ = few, high-confidence constraints; high ζ = many constraints (and more chance of conflict). This dial — not the choice of normalization — is the real lever, and it is why BONESIS needs *some* determinate state-changes to model dynamics at all (too-strict a binarization starves the solver; too-loose injects noise). Normalization chains: UQ (75th-pct of non-zero, geomean-centred; Bullard 2010) → log2(x + 1 %-pctile pseudocount) → ComBat (log-scale, batch = experiment). ComBat-seq is a separate negative-binomial batch correction on raw counts. All chains drop all-zero genes; replicates collapse by majority vote to one condition + one control signature.

**Dropped: `uqlog`, `uqcombat` as binarization bases.** The DESeq2-direction fidelity test (§4.1) shows the **log2 step** in those pipelines costs 15–25 points of DEG-direction recall via abstention, while UQ-only stays top-tier — so they are removed from the binarization grid *for cause* (the reasoning is kept here, not dropped silently). log2 is removed only from the **binarization** path; it is retained inside the UQ+ComBat **PKN-correlation** pipeline, where variance stabilisation aids Pearson — a distinct role.

### 1.4 Boolean inference and the minimal comparison set

NORDic `network_identification` → BONESIS over the PKN + binarized constraints, on the **full experiment combo only**, STRING 0.5, limit = 100, max-clause = 3, connected. The comprehensive **reproduction sweep** (retained as the full record) is **18 PKN × 5 binmode × 19 ζ (0.01–0.10) × 2 cells = 3 420 jobs**, including both metrics and both FDR levels; per (PKN, binmode) we select the **highest-ζ solved** model. Because that grid is too large to *narrate*, the headline foregrounds four end-to-end pipelines:

| | PKN (correlation filter) | Binarization | Role |
|---|---|---|---|
| **P1** | raw, per-exp Spearman/Fisher, FDR05 | raw (qnorm) | **primary** — rule-compliant, simplest, no confounded batch correction |
| **P2** | ComBat-seq, per-exp Spearman/Fisher, FDR05 | ComBat-seq (qnorm) | **batch-corrected arm** — "we corrected batch"; tested, not default |
| **P3** | UQ+ComBat, per-exp Spearman, FDR05 | uq (no-qnorm) | **magnitude arm** — the no-qnorm / size-factor philosophy |
| **V** | UQ+ComBat, pooled Pearson, FDR05 | uq (no-qnorm) | **literature comparator** — the faithful Vandenbon 2022 recipe |

P1, P2, V already existed in the sweep; **P3 (UQ+ComBat *Spearman*) has now been built and validated** (the UQ family had been Pearson-only). Its selected-model Lenient rate lands inside the experiment-driven noise band (POD 0.45, PEC 0.18; §4.6) — consistent with §3.3 (no pipeline is statistically distinguishable). P3 was a missing-PKN swap, not a re-rank: it does not move the headline or the carried-forward choice.

### 1.5 Validation

Each selected model is scored against literature perturbation→phenotype experiments (`Pert_genes_val_{cell}.tsv`): **MaBoSS** (primary, 20 000 trajectories, constant-folded network) and MPBN (cross-check). **Lenient pass** = expected phenotype is the model's *dominant* terminal phenotype (probabilities are not trusted — the literature experiments carry too many compounded factors). A **structural-validity check** records whether the perturbed gene and readout lie in the same connected component. Statistics: logistic mixed-effects models with experiments as a random effect (lme4 / easystats).

---

## 2. Results — what the inference produces

### 2.1 Everything solves, so solvability cannot select

All 3 420 jobs completed. **PEC: 763/1710 solved (45 %); POD: 389/1710 solved (23 %)**; **FDR005 ≈ FDR001** (PEC 398 vs 365; POD 214 vs 175); checked on the four headline pipelines specifically, FDR001 solves all four in both cells with no consistent edge (#ζ-solved POD 3/2/4/8 vs FDR005 3/4/2/9; PEC 2/11/6/14 vs 2/11/11/14), and its selected-model validation swings are **direction-inconsistent across cells** (e.g. P1 +0.22 in POD but −0.05 in PEC; P2 −0.05 in POD but +0.33 in PEC) — inside the experiment-driven noise of §3.3, not an FDR effect; FDR001's only real difference is a sparser network. Crucially, **every PKN × binmode pair solves at some ζ in both cells** — so solvability is a property of the determinacy dial, not a discriminator between pipelines. The top-solving binarization mode is **cell-specific**: in PEC, ComBat-seq tops at 56 %; in **POD the qnorm-free UQ mode leads at 26 %**, with ComBat-seq near the bottom (19 %). We therefore make **no blanket "densest mode solves most" claim** — denser constraints generally make joint satisfaction *harder*, consistent with the conflict-driven picture (§3.3); PEC's result is a local feature of that cell. The 4-experiment POD joint is markedly harder than the 2-experiment PEC.

### 2.2 The inferred network is a functional re-weighting of the prior

The inferred network is a strict subsample of the meta-DEG prior (**1 119 / 2 914 prior genes for POD; 1 108 / 2 892 for PEC** — canonical raw-Spearman FDR005 ζ0.015). A differential over-representation analysis localises the functional shift **almost entirely to the co-expression filter** (over-represents cell-cycle, cellular-component-organisation, nucleic-acid-metabolism; drops membrane receptors, transporters, xenobiotic metabolism); the subsequent Boolean inference and connectivity trimming is functionally **neutral**. *The filter selects co-regulated machinery and removes genes whose expression does not co-vary across the panel — a deliberate trade of prior breadth for data-driven, co-regulated specificity, not a random loss of biology.*

### 2.3 The network's signs are data-derived and activation-skewed

Following directly from §1.2, we quantified how much of the network's *logic* is curated versus data-derived, on the carried-forward P1 PKN (raw-Spearman-perexp-FDR05) and its selected solution (ζ = 0.02):

- **PKN:** 25 527 directed edges, of which only ~6 % carry a curated STRING sign; the rest were signed by the correlation step. Result: **24 663 activation vs 864 inhibition (96.6 % activation)**. **3 246 edges (12.7 %)** are *noise-signed* — sign = 2 resolved from a near-zero combined |ρ| (< 0.30).
- **Selected solution:** 1 184 regulator→target interactions, **96 % activation** (mirroring the PKN), and **201 of them (17 %) come from noise-signed edges**.

So ~1 in 6 regulatory signs in the carried-forward model rests on a near-zero correlation, and the model is near-all-activator because co-expression skews positive and inhibitors frequently co-express with their targets. This is neither negligible nor dominant; it motivates the sign-resolution sensitivity in §4.3. The honest methods statement is that the network's signs are **predominantly data-derived (STRING supplies ~6 %)** with a systematic activation bias.

---

## 3. Results — how well it validates, and why it cannot be graded

### 3.1 Validation rankings exist, but sit within noise

Ranking selected models by MaBoSS Lenient surfaces apparent winners and a recurring **family** signal (raw-Spearman and ComBat-seq priors with `raw`/`uq` binarization near the top). The networks reproduce a meaningful baseline of reported phenotypes (POD ≈ 38 %, PEC ≈ 23 %). But the per-model differences do not survive statistical scrutiny (§3.3) — the "winners" are *family-representative*, not statistically unique.

### 3.2 Most validation tests are structurally vacuous

In the inferred networks the perturbed gene reaches a tested readout (same connected component) in only **1–6 of ~12 experiments per model (PEC)** and a minority in POD; **no** experiment is structurally valid across all top models. **Passes concentrate on experiments where the perturbation is *disconnected* from the readout** — i.e. they largely measure the readout's resting value matching the literature, not the perturbation driving it. *(We state this as the qualitative pattern it is. An earlier draft cited a pass-rate/connectivity correlation of r = −0.42 (PEC) / −0.04 (POD); that coefficient was computed ad-hoc, is not persisted by `panel_samecomp_pass.py`, and a same-component reconstruction does not reproduce its sign — so we defer a signed coefficient until "connectivity" is defined and the computation saved.)*

### 3.3 The central statistical verdict

Logistic mixed model `pass ~ … + (1|experiment)`, MaBoSS, N = 20 000, easystats `performance`:

| | experiment ICC | model ICC | best model (BIC) | overdispersion |
|---|--:|--:|---|---|
| **PEC** | **0.39** | **0.000** (singular) | experiment-only null (wt 0.91) | none (1.02) |
| **POD** | **0.30** | **0.014** | experiment-only null (wt 0.74) | none (1.0) |

Variance decomposition `pass ~ zeta + (1|pkn) + (1|binmode) + (1|pkn:binmode) + (1|experiment)`:

| factor | PEC | POD (full) | POD (≥80 % panel) |
|---|--:|--:|--:|
| PKN | 0.0 % | 1.0 % | 1.5 % |
| binmode | 0.3 % | 0.2 % | 0.2 % |
| PKN × binmode | 0.0 % | 0.4 % | **4.0 %** |
| **experiment** | **39 %** | **30 %** | **33 %** |
| model discriminability | 0.3 % | 1.5 % | **5.7 %** |

LRT vs the experiment-only null: **PEC** every factor non-significant (+PKN p = 0.999, +binmode 0.62); **POD** +PKN significant (p = 0.032), +binmode not (p = 0.33); **ζ not a confound** anywhere. **Read:** experiment difficulty dwarfs every model knob (experiment ICC 0.30–0.39 vs model ICC ≤ 0.014). The PKN carries the only weak signal, and only in POD; binarization carries none. **No PKN+binarization combination is statistically crowned** — which is the pivot for §4: selection must come from outside the validation panel.

### 3.4 The same holds *within* a model: the 100-solution space

BONESIS enumerates up to 100 solutions per (PKN, binarization) and NORDic selects one by its DS/CL/GT desirability. To test whether that selection matters — and whether the panel can rank *solutions within one model* any better than it ranks models — we characterised the full 100-solution space of the carried models and, for cross-cell comparability, of **both cells under both pipelines** (raw-Spearman and ComBat-seq-Spearman).

**Structurally the 100 solutions are diverse, not near-identical.** Every solution is a distinct edge-set (mean pairwise Jaccard 0.07–0.14): similar in *size* (tight edge-count IQR) but different in *composition*, with the largest connected component spanning only ~10–360 of the ~1,100–1,700 nodes — most of each network is fragmented (the structural basis for the perturbation-independent passes below). The selected solution sits at the dense, well-connected end but is **not the densest** (POD: rank 86/100 by edge count) — NORDic's criterion is desirability, not density (`figures/solution_space_struct_{Podocyte,PEC}.png`).

**Validation cannot rank the solutions, and the models do not exceed a permutation null.** Scoring all 100 solutions per configuration on a common panel (every experiment scorable by ≥1 solution; a solution missing the gene scores that experiment fail) against a **readout-shuffle null** (expected 0/1 permuted among each experiment's readout genes), the median pass-rate sits **at the null** in every configuration:

| configuration | pass-rate median | readout-shuffle null [IQR] |
|---|--:|--:|
| POD raw-Spearman | 0.32 | 0.26 [0.19–0.32] |
| POD ComBat-seq-Spearman | 0.29 | 0.27 [0.22–0.33] |
| PEC raw-Spearman | 0.14 | 0.13 [0.07–0.21] |
| PEC ComBat-seq-Spearman | 0.21 | 0.19 [0.14–0.29] |

(`figures/solution_space_validation/validation_{POD,PEC}_nobaseline.png` — pass distribution + the desirability-selected solution + the perturbation-driven/-independent split.) The selected solution is a **middling validator** (13th–54th percentile within its 100), not the best; only **14–29 % of passes are perturbation-driven** (the perturbed gene reaches the readout), the rest perturbation-independent (the readout at its default state); and the variance is again experiment-dominated — across the 100 solutions, **78–87 % of pass-rate variance is between experiments and ≈ 0.01 between solutions** (solution ICC ≈ 0), the across-solution echo of §3.3.

**Read:** the panel cannot rank solutions within a model any more than it ranks PKNs or binarizations; desirability selection neither helps nor hurts validation; the models do not clear a permutation null. Selection therefore rests on the data-fidelity anchors of §4.1, never the validation score.

---

## 4. Model and preprocessing selection — anchored outside the Boolean solving

Because solvability cannot discriminate (§2.1) and the validation panel cannot rank (§3.3), each preprocessing choice is made against a reference **independent of the ASP solving**.

### 4.1 Binarization → DESeq2 direction concordance (decided)

Each pipeline was scored against DESeq2 differential expression (median-of-ratios normalization — independent of the solver). At the inference ζ grid the discriminating metric is **directional recall** — the fraction of DESeq2 DEGs (padj < 0.005, |log2FC| > 1.5; driver excluded) recovered in the correct direction:

| pipeline | POD recall | PEC recall | tier |
| --- | --: | --: | --- |
| ComBat-seq | 0.66 | 0.67 | **top** |
| raw | 0.64 | 0.67 | **top** |
| UQ-only (`uq`) | 0.63 | 0.67 | **top** |
| `uqcombat` | 0.57 | 0.50 | bottom (dropped) |
| `uqlog` | 0.56 | 0.49 | bottom (dropped) |

raw, ComBat-seq and UQ-only preserve direction best (~63–67 %); the **log2 pipelines lose 15–25 points — the `log2(x+pseudo)` step, not UQ or ComBat, is the culprit**, hence `uqlog`/`uqcombat` are dropped. **Sign-flip rate ≈ 0** for every pipeline at the strict DEG cut (the deficit is *abstention*, not wrong direction); under a looser cut ComBat-seq introduces more directional flips, so **raw is the cleaner default** (clean under both cuts), ComBat-seq a corroborating arm.

### 4.2 Correlation metric → Spearman equals Pearson (decided)

On the two bases carrying both metrics (`raw`, `combatseq`; MaBoSS/folded/connected, Lenient):

- **Solvability:** no penalty (POD identical 9 = 9 both bases; PEC balanced — combatseq Spearman 9 vs Pearson 6, raw 5 vs 7).
- **Validation:**

| view | POD Spearman | POD Pearson | PEC Spearman | PEC Pearson |
|---|--:|--:|--:|--:|
| all solved (mean Lenient rate) | 0.402 | 0.398 | 0.269 | 0.335 |
| **selected** (highest-ζ, decision point) | **0.402** | **0.398** | 0.269 | 0.335 |
| selected, paired Wilcoxon | — | **p = 0.87 (ns)** | — | **p = 0.031** |

**POD is a dead tie** at the decision point (p = 0.87). **PEC shows a naive Pearson lean (p = 0.031)** — but that Wilcoxon is **pseudoreplicated** (all 20 models scored on the same ~9–14 PEC experiments), and the correct random-effects analysis (§3.3: PEC PKN variance 0.0 %, +PKN p = 0.999) puts it inside the experiment-driven noise. **Verdict:** the metric is statistically immaterial; we adopt **Spearman** as the headline on small-sample appropriateness (n = 6–8 ≪ 30) — *equivalent*, not better. (The metric does reshape sign composition — Pearson-on-log gives ~24 % inhibition on UQ+ComBat vs ~3 % on raw — which validation is blind to; another reason to choose on method.)

### 4.3 Sign-resolution sensitivity (done — both cells)

§2.3 established that ~94 % of candidate-edge signs are data-derived. A sizeable minority of each cell's P1 PKN edges are **noise-signed** (sign = 2 resolved from |ρ| < 0.3): POD **3 246 (≈ 13 %)**, PEC **2 509 (≈ 20 %)**. To test whether that matters *dynamically*, we built two perturbed copies of each cell's P1 PKN and re-inferred + re-validated at the carried operating point (POD ζ = 0.02, PEC ζ = 0.015; same params, **no timeout**; baselines P1 = **8/22 = 0.36** POD, **4/11 = 0.36** PEC):

- **DROP** — remove the noise-signed edges (POD → 22 281 edges; PEC → 9 979 edges).
- **FLIP** — invert their sign (worst-case stress test; POD 3 246 / PEC 2 509 signs flipped).

Both perturbations **solve in both cells** — a robustness result in itself: the constraint system does not depend on the noise signs. Re-validated (MaBoSS/folded/20 k) against the carried baseline (Lenient *rate* = exp_pass / exp_total; denominators differ because edge removal/flipping changes which experiments are scorable):

| | POD (carried 0.36) | PEC (carried 0.36) |
|---|---|---|
| **DROP** (signs' edges removed) | 6/18 = **0.33** | 4/10 = **0.40** |
| **FLIP** (signs inverted) | 4/17 = **0.24** | 3/11 = **0.27** |

Structurally the scaffolds stay intact (re-inferred `solution.bnet`): DROP POD 2 162 nodes / 22 281 edges / 1 127 nontrivial fns, PEC 1 573 / 9 979 / 787; FLIP POD 2 301 / 25 519 / 1 190, PEC 1 721 / 12 480 / 863 — DROP loses only the sparse low-|ρ| edges, FLIP preserves topology. Figures: `sweep_reports/sign_sensitivity/{pod,pec}_sign_{carried,DROP,FLIP}_network.png`.

**Verdict (decided, per cell):**
- **DROP is robust in both cells** (POD 0.33 vs 0.36; PEC 0.40 vs 0.36). Discarding the predominantly-data-derived edges whose sign came from |ρ| < 0.3 does **not** degrade validation — as a *set* the noise signs are **not load-bearing**. Shown per-cell, PEC at the harder 20 % (vs POD 13 %).
- **FLIP is a downward nudge, larger in POD.** PEC 0.36 → 0.27 (one pass, **within the MaBoSS ±1–2 sampling band**); POD 0.36 → 0.24 (8 → 4 passes, modestly beyond pure sampling). Inverting the weak-correlation signs perturbs behaviour but does not collapse the model — the signs carry *some* information, more so in POD.
- **Honest subtlety:** POD FLIP's *gene-level* accuracy *rises* (0.72 → 0.86) while its *joint-phenotype* Lenient rate falls — it gets more individual readout genes right but fails the all-at-once phenotype more often (marginal vs joint), so FLIP redistributes error rather than being uniformly worse.

Net: the activation-skewed, predominantly-data-derived sign resolution is **not a hidden load-bearing assumption**. DROP shows the edge set is robust to discarding the weak signs; FLIP shows only a noise-band-to-modest sensitivity to inverting them. Gating sign resolution at |ρ| ≥ 0.3 (i.e. the DROP network) is therefore a defensible, near-cost-free conservative option. *(Artifacts: `data/{podocyte,pec}_data/pkn_sweep/pkn_*_raw_spearman_perexp_FDR005_{DROP,FLIP}.tsv`; `Sweep_{Podocyte,PEC}/signfix_sign_sensitivity/`.)*

### 4.4 PKN edge selection → anchor-preservation test (future)

A clarification that matters: **the PKN is not built from scratch.** Every candidate edge already lies in the disease-curated meta-DEG + STRING background, so the network is **anchored before filtering**; the correlation filter only **selects a subset** of already-biology-backed edges. The open question is therefore whether that *selection* is biologically non-random — testable by comparing the surviving edge set against **size-matched random draws from the same DEG-set background** for enrichment in an independent reference: CORUM/Reactome co-complex/pathway membership (generic), and, better, a **kidney/podocyte co-expression atlas** (GIANT / HumanBase kidney, podocyte single-cell) for cell-specific co-regulation. surviving > random ⇒ the filter *refines* the anchor; ≈ random ⇒ it is selecting on the batch/PC axis. This is the anchor-preservation test the validation panel cannot provide.

### 4.5 FDR sensitivity (full comparison)

We fixed the BH-FDR level on solver-independent grounds — DESeq2 direction fidelity (§4.1), metric appropriateness (§4.2), and sign sensitivity (§4.3) — **not** on any validation pass-rate. We did **not** use the rates in the table below to choose between FDR levels; FDR is a sub-level of the PKN factor, which the §3.3 GLMM shows explains only ~0–1.5 % of validation variance (POD) and 0.0 % (PEC; +PKN p = 0.999), against an experiment ICC of 0.30–0.39. The comparison is reported for transparency, to demonstrate the FDR choice is non-load-bearing.

| Cell | Pipeline | #ζ-solved /19 (FDR005 / FDR001) | Selected Lenient rate (FDR005 / FDR001) | Δ (FDR001 − FDR005) |
|---|---|---|---|---|
| POD | P1 raw-Spearman × raw | 3 / 3 | 0.36 (8/22) / 0.58 (14/24) | +0.22 |
| POD | P2 ComBat-seq-Spearman × combatseq | 4 / 2 | 0.45 (9/20) / 0.40 (10/25) | −0.05 |
| POD | P3 UQ+ComBat-Spearman × uq | 3 / 3 | 0.45 (13/29) / 0.52 (13/25) | +0.07 |
| POD | V UQ+ComBat-pooled-Pearson × uq | 9 / 8 | 0.35 (7/20) / 0.40 (10/25) | +0.05 |
| PEC | P1 | 2 / 2 | 0.36 (4/11) / 0.31 (4/13) | −0.05 |
| PEC | P2 | 11 / 11 | 0.17 (2/12) / 0.50 (6/12) | +0.33 |
| PEC | P3 | 11 / 15 | 0.18 (2/11) / 0.23 (3/13) | +0.05 |
| PEC | V | 14 / 14 | 0.25 (3/12) / 0.25 (3/12) | 0.00 |

*Higher rate ≠ better model here (see §3.2): each FDR level yields a different network and therefore a different set of scorable experiments, so the FDR005 and FDR001 rates are computed over different panels (note the differing denominators, e.g. POD-P1 22 vs 24) and are not like-for-like.*

**Verdict — the panel cannot distinguish the two FDR levels, and the swings it does produce are themselves evidence of that.** Under the §3.3 experiment-random-effect model these differences are not attributable to FDR (a sub-level of a PKN factor explaining ~0–1.5 % of variance); we did not — and given that variance decomposition could not meaningfully — fit a separate FDR contrast, so we make no per-cell significance claim. Consistent with this, the rate moves up for some pipelines (POD-P1 0.36→0.58, PEC-P2 0.17→0.50) and down or flat for others (POD-P2 0.45→0.40, PEC-P1 0.36→0.31); across the eight cells FDR001 is higher in five, lower in two, tied in one, with the sign of the difference flipping across cells for the same pipeline (P1 +0.22 POD / −0.05 PEC; P2 −0.05 POD / +0.33 PEC) — inconsistent with any systematic FDR effect. The panels are also tiny (n ≈ 11–25), so binomial 95 % CIs span ≈ ±0.2–0.3 and overlap across FDR levels in every cell (e.g. PEC-P2 [0.00, 0.38] vs [0.22, 0.78]); even ignoring the per-experiment clustering that further shrinks the effective N (§3.3 ICC 0.30–0.39), no pairwise difference is significant (POD-P1 Fisher p ≈ 0.16; PEC-P2 p ≈ 0.19). The large, sign-inconsistent swings (PEC-P2 0.17→0.50, POD-P1 0.36→0.58) therefore illustrate that the panel does not stably track network quality, reinforcing §3.3 rather than favouring FDR001 — we accordingly do **not** report the higher FDR001 rates (0.58, 0.50) as evidence for FDR001. The only stable difference between the levels is structural: FDR001 is sparser, which carries a small aggregate solvability cost (FDR005 solves marginally more overall — §2.1: POD 214 vs 175, PEC 398 vs 365) and no validation benefit this panel can resolve. Sparsity may be preferred as a secondary tie-break on interpretability grounds, but it is not a primary selection criterion.

### 4.6 Minimal-set head-to-head and recommendation

Selected models (highest-ζ solved; MaBoSS Lenient):

| pipeline | POD ζ / rate | PEC ζ / rate |
|---|---|---|
| **P1** raw-Spearman × raw | 0.02 → **0.36** | 0.015 → **0.36** |
| **P2** ComBat-seq-Spearman × combatseq | 0.025 → **0.45** | 0.06 → 0.17 |
| **P3** UQ+ComBat-Spearman × uq | 0.02 → **0.45** | 0.06 → 0.18 |
| **V** UQ+ComBat-pooled-Pearson × uq (Vandenbon) | 0.05 → 0.35 | 0.075 → 0.25 |

All four land inside the 0.13–0.45 band that §3.3 attributes to experiment-driven noise — **no pipeline is statistically distinguishable**. The recommendation therefore rests on the external anchors, not the validation score: **headline P1** (raw binarization — top DEG-fidelity, clean under both DEG cuts, no confounded batch correction; Spearman — rule-compliant, equivalent to Pearson), with **P2** as the batch-corrected corroboration. Batch correction is reported as **tested and roughly neutral-to-helpful, not the default**.

---

## 5. Discussion

### 5.1 What the validation does and does not tell us

It is a **coarse sanity check** — the networks reproduce a meaningful baseline of reported phenotypes — but it **cannot grade or rank** them, for two compounding reasons: (i) the literature panel is extremely heterogeneous (experiment ICC ≈ 0.3–0.4 — some perturbations are reproduced by nearly all models, others by none, *regardless of model*); (ii) most tests are structurally vacuous (§3.2). **The limiting factor is the instrument, not the models** — which are *plausible* and *mutually similar*. Experiments are modelled as a **random** effect (Clark 1973; Baayen et al. 2008): the large experiment variance is a property of the *test set*, and is precisely why the GLMM is required — raw pass-counts would have produced a falsely confident ranking. The same holds *within* a single model (§3.4): across its 100 enumerated solutions the pass-rate sits at a readout-shuffle null, the desirability-selected solution is a middling validator, and 78–87 % of pass variance is again between experiments (solution ICC ≈ 0) — so neither the model nor the solution-within-it can be graded by this panel.

### 5.2 Why the preprocessing sweep is confounded — and why that is interpretable, not fatal

The "factorial" is not clean. `raw` and `combatseq` binarization largely **converge** (per-experiment qnorm re-ranks within each experiment, attenuating the upstream normalization); the real binarization split is **qnorm (rank-based) vs no-qnorm UQ (magnitude-based)** — a philosophy, not a knob. The POD cell-line identity (§1.1) means "confounded" here = *batch ⟂ perturbation*, **not** "uninterpretable": between-study POD variation is mostly technical, which is why batch correction is defensible there and why raw ≈ ComBat-seq. PEC differs (cross-species = real biology). On the correlation side, `raw_pearson` is the statistically weakest filter (Pearson on heteroscedastic un-logged counts), yet it "validated well" — **there is no real tension to explain**: per §3.3 the validation cannot rank, so "validated well" is *itself within noise*, the same instrument limitation, not a hidden edge.

### 5.3 Limitations and honest caveats

- **Sign provenance & skew (§2.3).** ~94 % of candidate-edge signs are data-derived; the network is ~96 % activation. The **DROP/FLIP sensitivity (§4.3, now run in both cells)** shows the noise signs are **not load-bearing as a set** (DROP robust: POD 0.33, PEC 0.40 vs carried 0.36) with only a noise-band-to-modest sensitivity to inversion (FLIP) — so the activation skew is a *disclosed property, not a hidden dependency*; the methods still state plainly that STRING supplies only ~6 % of signs.
- **The combined edge score `STRING × |ρ|` cannot self-validate** — it embeds STRING, so ranking PKNs by STRING-overlap is circular; the score is a heuristic weight, not a calibrated confidence.
- **Generic references are a high bar** for an already disease-curated prior — the §4.4 overlap test must use the DEG gene set as background (curation alone would fake enrichment) and is strongest with a kidney-specific atlas.
- **Validation discriminative power is bounded by structural vacuity (§3.2)** — only purpose-built experiments whose perturbation is wired to the readout could probe dynamics.

### 5.4 Future improvements

- ~~Run the sign sensitivity / build P3~~ **— both done** (§4.3 DROP/FLIP re-inference + re-validation, both cells; §4.6 P3 UQ+ComBat-Spearman built + validated, in-band).
- **Cell-specific coregulation reference (§4.4)** — score PKN edges against a glomerular/podocyte co-expression atlas.
- **Persist a defined pass-rate/connectivity statistic (§3.2).**
- **Discriminative perturbation experiments** with connected pert→readout paths — the only route to a validation that can rank models.

### 5.5 Statistical-methods justification

Logistic GLMM with experiments as a crossed random effect, partial-pooled per-model estimates, and easystats model comparison (`compare_performance`, `test_likelihoodratio`, `model_parameters`, Nakagawa R², ICC, singularity/overdispersion checks): Clark (1973); Baayen, Davidson & Bates (2008); Jaeger (2008); Bolker et al. (2009); Bates et al. (2015); Gelman & Hill (2007); Harrison et al. (2018). Full list: `sweep_reports/VALIDATION_STATS_JUSTIFICATION.md`.

---

## Appendix — artefacts

Per cell, under `Sweep_{PEC,Podocyte}/signfix_matrix/`: `REPORT_{cell}.md`, `VALIDATION_SUMMARY_{cell}.tsv`, `GLMER_{cell}.{tsv,txt}`, `GLMER_DECOMP_{cell}.txt`, `EASYSTATS_COMPARE_{cell}.txt`, `PERFORMANCE_{cell}.txt`, `PANEL_SAMECOMP_{cell}.tsv`, `longtable_{cell}.csv`, plus per-model `validation/connected/folded/`.
Binarization fidelity: `sweep_reports/binarization_fidelity/{pipeline_score.csv, fig_*}`; script `src/02_experiment_dataset/binarization_confusion_pipelines.py`.
Sign sensitivity: `data/podocyte_data/pkn_sweep/pkn_pod_raw_spearman_perexp_FDR005_{DROP,FLIP}.tsv`; `Sweep_Podocyte/signfix_sign_sensitivity/job_{DROP,FLIP}.json` (run with `condor_sweep/worker.py`, validate with `src/04_validation/validate_model_matrix.py --headline-only --engines maboss --sample-count 20000`).
Solution-space characterisation: `src/04_validation/solution_space_validation.py`; structure `figures/solution_space_struct_{Podocyte,PEC}.png`; validation `figures/solution_space_validation/validation_{POD,PEC}_nobaseline.png` + per-config `{POD,PEC}_{raw,combatseq}_per_{exp,solution}.csv` (2×2 cell × pipeline, pass = dominant phenotype, readout-shuffle null).
Curated models: `models/promising_cross_exp/{top_strict,top_lenient}/`.

*Status: inference complete (3 420-job reproduction sweep, Pearson-inclusive); headline metric Spearman (verified equivalent, §4.2); validation final (MaBoSS N = 20 000); statistics settled (§3.3); binarization fidelity decided (§4.1 → raw/ComBat-seq/UQ-only over the dropped log2 pipelines); sign provenance quantified (§2.3); solution-space characterised (§3.4 → models ≈ readout-shuffle null, selected solution middling, solution ICC ≈ 0; 2×2 both cells). DROP/FLIP sign-sensitivity done both cells (§4.3 — DROP robust, FLIP noise-band/modest, both solve); P3 UQ+ComBat-Spearman built + validated (§4.6, in-band). Pending: cell-specific coregulation reference (§4.4); persisted pass-rate/connectivity statistic (§3.2).*
