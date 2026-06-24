# Validation ranking — statistical justification (citable)

How we compare the ~90 candidate Boolean models on the binary **lenient** outcome
(pass = expected phenotype is the model's *dominant* terminal phenotype under MaBoSS,
asynchronous/folded) without the selection bias of intersecting top-ranked models'
scorable sets.

## Methods paragraph (adapt for thesis)

We rank candidate Boolean models by the number of literature perturbation→phenotype
experiments they reproduce, but because models cover different, overlapping experiment
subsets, simply intersecting the scorable sets of top-ranked models induces selection
and compounding bias. To obtain a ranking-independent denominator we pre-specify a
fixed panel of experiments scorable in ≥80% of models. We then analyse the binary
pass/fail outcomes with a logistic mixed-effects model (GLMM), `pass ~ model +
(1|experiment)`, and a fully crossed-random variant `pass ~ (1|model) + (1|experiment)`
(Bates et al. 2015; Bolker et al. 2009). Treating experiments as a random effect,
rather than conditioning on the specific sampled perturbations, lets inference
generalize to the broader population of literature perturbations and directly avoids
the language-as-fixed-effect fallacy (Clark 1973; Baayen et al. 2008; Jaeger 2008).
Per-model rankings use shrunken partial-pooling estimates, which stabilize sparsely
scored models toward the population mean (Gelman & Hill 2007; Harrison et al. 2018).

## Assumptions & caveats

- **Quasi/complete separation, small per-model n.** Some models pass (or fail) all of
  their scorable tests, so a fixed-effect `model` term gives unstable coefficients. The
  crossed-random form `(1|model)` shrinks all-pass/all-fail models toward the population
  mean → finite, comparable rankings (Gelman & Hill 2007; Harrison et al. 2018). We also
  fit with weakly-informative priors (variational Bayes), an additional regularizer.
- **ICC interpretation.** The experiment-level variance component is the share of
  outcome variance set by *which experiment* (some perturbations are reproduced by
  almost all models, others by almost none). A high experiment ICC confirms experiments
  must be a random effect, not exchangeable fixed conditions (Bolker et al. 2009).
- **GLMM over ANOVA-on-proportions.** Pass/fail is binary with unequal, model-specific
  denominators and non-constant variance; ANOVA on per-model proportions violates
  normality/homoscedasticity, ignores the binomial mean–variance link, and discards the
  crossed item structure (Jaeger 2008; Bolker et al. 2009).
- **Tooling.** Specified in the `lme4`/`glmer` idiom (Bates et al. 2015); with small n
  and separation, ML/Laplace can be unstable, so we fit via a Bayesian variational
  approximation that yields posterior uncertainty on the shrunken per-model estimates.

## Empirical result (this study)

- **Experiment-level ICC = 0.48 (PEC) / 0.36 (POD)** — 36–48% of pass/fail variance is
  attributable to experiment difficulty, not model quality → experiments-as-random-effect
  is required, and per-model differences are modest (pass-probabilities cluster ~0.37–0.57
  PEC, ~0.51–0.65 POD). No single model dominates; ranks are close and within uncertainty.
- Fixed ≥80% panel: **9 experiments (PEC), 14 (POD)** — the ranking-independent denominator.

Script: `src/04_validation/mixed_model_validation.py` (fixed panel + GLMM).

## References

- Baayen, R. H., Davidson, D. J., & Bates, D. M. (2008). Mixed-effects modeling with crossed random effects for subjects and items. *Journal of Memory and Language*, 59(4), 390–412. doi:10.1016/j.jml.2007.12.005
- Bates, D., Mächler, M., Bolker, B., & Walker, S. (2015). Fitting Linear Mixed-Effects Models Using lme4. *Journal of Statistical Software*, 67(1), 1–48. doi:10.18637/jss.v067.i01
- Bolker, B. M., Brooks, M. E., Clark, C. J., Geange, S. W., Poulsen, J. R., Stevens, M. H. H., & White, J.-S. S. (2009). Generalized linear mixed models: a practical guide for ecology and evolution. *Trends in Ecology & Evolution*, 24(3), 127–135. doi:10.1016/j.tree.2008.10.008
- Clark, H. H. (1973). The language-as-fixed-effect fallacy: A critique of language statistics in psychological research. *Journal of Verbal Learning and Verbal Behavior*, 12(4), 335–359. doi:10.1016/S0022-5371(73)80014-3
- Gelman, A., & Hill, J. (2007). *Data Analysis Using Regression and Multilevel/Hierarchical Models*. Cambridge University Press. doi:10.1017/CBO9780511790942
- Harrison, X. A., Donaldson, L., Correa-Cano, M. E., Evans, J., Fisher, D. N., Goodwin, C. E. D., Robinson, B. S., Hodgson, D. J., & Inger, R. (2018). A brief introduction to mixed effects modelling and multi-model inference in ecology. *PeerJ*, 6, e4794. doi:10.7717/peerj.4794
- Jaeger, T. F. (2008). Categorical data analysis: Away from ANOVAs (transformation or not) and towards logit mixed models. *Journal of Memory and Language*, 59(4), 434–446. doi:10.1016/j.jml.2007.11.007
