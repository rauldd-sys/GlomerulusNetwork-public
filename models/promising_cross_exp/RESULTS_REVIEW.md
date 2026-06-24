# Consolidated Review — Thesis Results Chapter

*Strict 4-lens adversarial review (statistics, claims-vs-data honesty, clarity, completeness) of
`results_chapter_DRAFT.tex`, synthesised 2026-06-22. Terminology rule enforced throughout: use
**nil-expected / perturbation-independent / perturbation-driven / all-off baseline**; never "vacuous",
"trivial", "null phenotype", or "KD-bias". Scope every nil/all-off statement to POD vs PEC explicitly.*

## 1. Verdict

Numerically sound and structurally coherent, but **major revisions required before committee submission**.
Three load-bearing corrections cut across all four lenses: (a) the **nil/all-off asymmetry is cell-specific**
— a genuine triviality artefact in podocytes but only a weak test in PEC, and the draft asserts it
universally; (b) the chapter **conflates "specific" (non-nil-expected) passes with "perturbation-driven"
passes**, hiding that even the best model's passes are overwhelmingly perturbation-independent; (c) three
material new findings — **recall/validation decoupling**, the **selection-bias outlier caveat**, and the
**cell-specific nil quantification** — are missing. The GLMM justification, sign-sensitivity test, variance
decomposition, and the honest "no winner" disclosure are genuine strengths to keep.

## 2. MUST-FIX (would fail committee scrutiny)

**M1. §res-glmm "what the validation does not claim" — the all-off/nil artefact is asserted universally but is true ONLY for POD.**
Offending: *"A lead driven by the trivial all-off phenotype is an artefact, not a selection criterion."*
POD: all-off = 44.6% of trajectories, nil-expected pass 0.55 vs specific 0.22 (2.4×) — genuine triviality.
PEC: all-off = 18.8%, nil 0.21 < specific 0.34 — a *weak* test, not gamed. Replace with two cell-specific
sentences (POD = artefact; PEC = weak test). Remove "trivial".

**M2. §res-validation / §res-topology — "specific" passes conflated with "perturbation-driven".**
"Specific" (non-nil-expected readout) ≠ "perturbation-driven" (perturbed gene and readout in the same
connected component). Add the decomposition explicitly: *only 14–29% of passes are perturbation-driven;
the rest are perturbation-independent (readout at its default state). Most specific passes are
perturbation-independent.*

**M3. ADD selection-bias outlier caveat (§res-topology).**
*The best-validating PEC model (raw-Spearman, ζ=0.01) is a 98th-percentile outlier within its own
100-solution space (median strict 2/14; selected 6/14 = the all-off floor). Of its 6 specific passes only
1 is perturbation-driven; across 100 solutions ~7% of passes are perturbation-driven.* Also report selected
percentile ranks per config (POD/PEC × raw/combatseq) to show selection doesn't *degrade* validation.

**M4. ADD recall/validation decoupling (§res-validation or §res-fullsweep).**
*A binarisation's directional DESeq2 recall does NOT predict its validation lenient rate (Spearman
r=−0.04, p=0.85 podocyte; r=−0.24, p=0.09 PEC).* Reinforces experiment-ICC ≫ model-ICC.

**M5. §res-glmm — ICC reported without uncertainty and POD/PEC conflated.**
*"model at most 0.014"* obscures that model ICC = 0.000 (PEC) / 0.014 (POD). State both, and give experiment
ICC with CIs: 0.30 [0.19,0.39] POD / 0.35 [0.17,0.55] PEC (bootstrap); note whether point or interval.

**M6. tab:binfidelity — recall means with no denominator/spread, AND the at-ζ caveat is missing (CRITICAL).**
The 0.64–0.67 means are **pooled over ζ and dominated by high ζ (≈0.88–0.92 at ζ0.10)**, but the inferred
models sit at low ζ (solvability-forced) where concordance is 0.22–0.35 (POD top models 0.29–0.35; best PEC
genuine model raw-ζ0.01 = 0.22). ADD: the binarisation–solvability trade-off — high ζ pins more genes →
higher DESeq2 concordance but unsatisfiable joint constraints; the inference is forced into the low-ζ,
low-concordance corner. Caption must state pooling (ζ=0.01–0.10), n, and spread.

**M7. ADD cell-specific nil quantification (§res-validation, near the baseline-rate sentence).**
*Baseline pass rates are largely nil-driven in podocytes (~72% of lenient passes nil-expected; specific
phenotypes pass only ~11%) but not in PEC.*

## 3. SHOULD-FIX (clarity / rigor)

- **S1.** §res-pipelines "no pipeline stands out" vs §res-topology "structurally distinct solutions" reads as a
  contradiction. Separate three claims: validation can't discriminate *pipelines*; can't discriminate
  *solutions*; structure nonetheless exists (Jaccard 0.07–0.14, ~284–298 modules, hubs).
- **S2.** §res-fullsweep "validate indistinguishably (ΔP=−0.3pp, p=0.79)" → "no significant difference". Note
  POD +6.9pp (p=0.0017) is small vs experiment variance (30–39%) and in the near-null regime.
- **S3.** §res-fullsweep paired metric test lacks methodology (test name, n paired units, MaBoSS ±1–2 noise).
- **S4.** §res-fullsweep Spearman-vs-Pearson edge overlap (56–81%, 95–99% sign) is a *prior justification*,
  not an inference result — move to §res-pkn or a dedicated subsection.
- **S5.** §res-topology "median pass rate at the null" / "solution ICC near zero" — specify median *across
  100 solutions*; null = readout-shuffle null (≠ perturbation-independent rate); quantify solution ICC ≤0.014.
- **S6.** §res-pkn sign-inversion under-reported — give all three arms (baseline/removed/inverted) with effect sizes.
- **S7.** §res-pkn explain the gene-accuracy-rises-while-joint-passes-fall anomaly (noise-signed edges aid joint
  coordination; inverting improves marginal calls at joint cost).
- **S8.** §res-validation runaway "Each model reproduces the panel at baseline. But ... so a pass often records
  resting value" — the "so" doesn't follow; rewrite the causal chain.
- **S9.** §res-binfidelity state that directional recall is the *only* DESeq2 metric (a deliberate limitation).
- **S11.** ADD multiplicity caveat: ~90 models tested; after Bonferroni (α≈0.0005) no single model exceeds background.
- **S12.** Explain the 23% POD vs 45% PEC solvability gap (2-exp PEC → fewer joint constraints, solves to ζ0.075
  vs POD 0.05) and the panel-skipping attrition (~1/3 POD, ~5/14 PEC skipped: perturbed gene disconnected).
- **S13.** §res-pipelines "no winner" is PEC-driven; qualify that POD shows a modest reproducible prior effect.

## 4. ADDITIONS (new results to fold in)

- **A1** recall/validation decoupling → §res-validation (M4).
- **A2** selection-bias outlier + percentile ranks → §res-topology (M3).
- **A3** cell-specific nil quantification (44.6% vs 18.8%; 0.55/0.22 vs 0.21/0.34; ~72% POD nil) → §res-validation, §res-glmm (M1, M7).
- **A4** a one-time pass-taxonomy paragraph (nil-expected / specific / perturbation-independent / perturbation-driven) in Methods or early Results — removes the M2 conflation at source.
- **A5** the binarisation↔solvability trade-off + at-ζ concordance (M6) → bridge §res-binfidelity and §res-solvability.
- **A6** GLMM implication: near-zero model ICC + experiment-only BIC preference ⇒ a single global rule set
  cannot capture experiment-specific phenotypes; inference valid only as a joint approximation.
- **A7** topology of the standouts (see report): all standouts share the carried models' fragmented,
  hub-consistent structure (FN1/CAV1/AKT1 backbone), reinforcing that pipeline choice barely moves topology;
  caveat that the "genuine" POD standout (raw-Spearman ζ0.015) is ~97% activatory (38/1142 inhibitory).

## 5. Strengths to keep

Numerical accuracy (all verified figures correct); GLMM justification (ICC/AIC/BIC/LRT, experiment dominance);
honest "no winner" disclosure; sign-sensitivity stress test; variance decomposition (experiment ≫ knobs);
clean solvability section with denominators/ζ bands; DESeq2-as-reference framing; transparent ortholog mapping;
correct POD-technical vs PEC-biological batch handling; solution-diversity honesty (low Jaccard, near-zero solution ICC).
