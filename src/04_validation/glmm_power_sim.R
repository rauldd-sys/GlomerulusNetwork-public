#!/usr/bin/env Rscript
# Simulation-based power analysis: how many (non-repeated) validation experiments would be needed
# for the GLMM to DETECT a model-discriminability effect of a given size?
#
# Data-generating model (matches the fitted validation GLMM):
#   logit P(pass_ij) = b0 + u_i + v_j ,  u_i ~ N(0, sigma_model^2)  (model i = 1..n_models, fixed),
#                                        v_j ~ N(0, sigma_exp^2)    (experiment j = 1..n_exp, VARIED)
# New experiments are assumed exchangeable with the existing ones (drawn from the same N(0,sigma_exp^2)).
# b0 and sigma_exp are taken from the real fit; sigma_model is set to match a TARGET model-ICC.
# Power = fraction of simulations where the model random effect is detected by a boundary-correct
# likelihood-ratio test (0.5*chi2_0 + 0.5*chi2_1 mixture, i.e. naive LRT p halved) at alpha=0.05.
#
#   Rscript glmm_power_sim.R <pod|pec> <n_exp> [n_sim=150]
.libPaths(c("/users/biocomp/duran/Rlibs", .libPaths()))
suppressMessages(library(lme4))
a <- commandArgs(trailingOnly=TRUE)
cell <- a[1]; n_exp <- as.integer(a[2]); n_sim <- if(length(a)>=3) as.integer(a[3]) else 150
set.seed(2026 + n_exp + ifelse(cell=="pec",1,0))
ctrl <- glmerControl(optimizer="bobyqa", optCtrl=list(maxfun=2e5))
root <- ifelse(cell=="pec","Sweep_PEC","Sweep_Podocyte")
d <- read.csv(sprintf("/projects/mending/Raul/%s/signfix_matrix/longtable_%s.csv", root, cell))
d$model <- factor(d$model); d$experiment <- factor(d$experiment)

## --- truth from the real fit (intercept + experiment variance) ---
m0 <- glmer(passed~1+(1|model)+(1|experiment), data=d, family=binomial, control=ctrl)
b0 <- unname(fixef(m0)[1])
ve <- as.data.frame(VarCorr(m0))$vcov[as.data.frame(VarCorr(m0))$grp=="experiment"]
n_models <- nlevels(d$model); RESID <- pi^2/3; se <- sqrt(ve)
icc2sd <- function(icc) sqrt(icc*(ve+RESID)/(1-icc))
ICCs <- c(0.014, 0.05, 0.10)   # observed-tiny / meaningful-threshold / substantial

sim_p <- function(sm){
  u <- rnorm(n_models, 0, sm); v <- rnorm(n_exp, 0, se)
  g <- expand.grid(model=1:n_models, experiment=1:n_exp)
  g$passed <- rbinom(nrow(g), 1, plogis(b0 + u[g$model] + v[g$experiment]))
  g$model <- factor(g$model); g$experiment <- factor(g$experiment)
  ff <- tryCatch(glmer(passed~1+(1|model)+(1|experiment), data=g, family=binomial, nAGQ=0, control=ctrl), error=function(e) NULL)
  rf <- tryCatch(glmer(passed~1+(1|experiment),           data=g, family=binomial, nAGQ=0, control=ctrl), error=function(e) NULL)
  if(is.null(ff)||is.null(rf)) return(NA_real_)
  lr <- max(0, 2*(as.numeric(logLik(ff)) - as.numeric(logLik(rf))))
  0.5*pchisq(lr, df=1, lower.tail=FALSE)            # boundary-correct mixture p
}

for(icc in ICCs){
  sm <- icc2sd(icc)
  ps <- replicate(n_sim, sim_p(sm)); ps <- ps[!is.na(ps)]
  cat(sprintf("RESULT cell=%s n_exp=%d n_models=%d icc=%.3f power=%.3f nsim_ok=%d ve=%.3f b0=%.3f\n",
              cell, n_exp, n_models, icc, mean(ps < 0.05), length(ps), ve, b0))
}
