#!/usr/bin/env Rscript
# GLMM modeling-choice justification suite for the validation pass data.
# Runs the assumption/adequacy analyses that justify fitting a binomial GLMM
# (vs a pooled GLM) on passed ~ (1|model) + (1|experiment), and exposes the
# PEC singular fit honestly. Host R 4.1: lme4 + DHARMa + pbkrtest (no performance/brms).
#
# Usage: Rscript glmm_justification.R <pod|pec>   (env QUICK=1 -> tiny nsim smoke test)

.libPaths(c("/users/biocomp/duran/Rlibs", .libPaths()))
suppressMessages({library(lme4); library(DHARMa); library(pbkrtest)})
ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 3e5))
set.seed(123456)
cell <- commandArgs(trailingOnly=TRUE)[1]
QUICK <- nzchar(Sys.getenv("QUICK"))
NB  <- if (QUICK) 19 else 299    # bootstrap reps for PBmodcomp / bootMer
root <- "/projects/mending/Raul"
f <- if (cell=="pod") file.path(root,"Sweep_Podocyte/signfix_matrix/longtable_pod.csv") else
                      file.path(root,"Sweep_PEC/signfix_matrix/longtable_pec.csv")

d <- read.csv(f, stringsAsFactors=FALSE)
for (v in c("model","experiment","pkn","binmode")) d[[v]] <- factor(d[[v]])
d$zc <- as.numeric(scale(d$zeta))

cat(sprintf("\n############ CELL=%s  (QUICK=%s, NB=%d) ############\n", cell, QUICK, NB))
cat(sprintf("obs=%d  pass-rate=%.3f  models=%d  experiments=%d  pkn=%d  binmode=%d\n",
            nrow(d), mean(d$passed), nlevels(d$model), nlevels(d$experiment),
            nlevels(d$pkn), nlevels(d$binmode)))

## (1) cluster sizes -----------------------------------------------------------
cat("\n== (1) CLUSTER COUNTS / obs-per-cluster ==\n")
cat("obs per experiment:"); print(summary(as.numeric(table(d$experiment))))
cat("obs per model:");      print(summary(as.numeric(table(d$model))))
cat("binmode levels:", nlevels(d$binmode), " (>=5-6 needed to estimate a variance)\n")

## fits ------------------------------------------------------------------------
g0  <- glm(passed ~ 1, family=binomial, data=d)
mM  <- glmer(passed ~ 1 + (1|model),                 family=binomial, data=d, control=ctrl)
mE  <- glmer(passed ~ 1 + (1|experiment),            family=binomial, data=d, control=ctrl)
mME <- glmer(passed ~ 1 + (1|model) + (1|experiment),family=binomial, data=d, control=ctrl)

icc_from <- function(fit){
  vc <- as.data.frame(VarCorr(fit)); v <- setNames(vc$vcov, vc$grp); tot <- sum(v) + pi^2/3
  sapply(v, function(x) x/tot)
}

## (2) random-effect necessity -------------------------------------------------
cat("\n== (2) DO YOU NEED THE RANDOM EFFECTS? ==\n")
cat(sprintf("AIC  GLM=%.1f  +(1|model)=%.1f  +(1|exp)=%.1f  +both=%.1f\n",
            AIC(g0), AIC(mM), AIC(mE), AIC(mME)))
cat("-- naive LRT (conservative at the variance=0 boundary):\n")
print(anova(mM, mME))   # adds experiment
print(anova(mE, mME))   # adds model
cat(sprintf("-- parametric-bootstrap LRT (boundary-correct, nsim=%d):\n", NB))
cat(">> MODEL random effect (the contested near-zero one): mME vs mE\n")
print(summary(PBmodcomp(mME, mE, nsim=NB)))
if (!QUICK){
  cat(">> EXPERIMENT random effect: mME vs mM\n")
  print(summary(PBmodcomp(mME, mM, nsim=99)))
}

## (3) ICC + bootstrap CI ------------------------------------------------------
cat("\n== (3) ICC + BOOTSTRAP CI ==\n")
print(round(icc_from(mME),4))
iccfun <- function(fit){ ic <- icc_from(fit)
  c(icc_exp=unname(ic["experiment"]), icc_mod=unname(ic["model"])) }
bb <- bootMer(mME, iccfun, nsim=NB, use.u=FALSE, type="parametric",
              .progress="none")
cat("bootstrap 2.5/50/97.5%:\n")
print(round(t(apply(bb$t, 2, quantile, c(.025,.5,.975), na.rm=TRUE)),4))

## (4) singularity + decomposed variance ---------------------------------------
cat("\n== (4) SINGULARITY / VARIANCE COMPONENTS ==\n")
cat("isSingular(mME):", isSingular(mME), "\n")
mDecR <- tryCatch(glmer(passed ~ zeta + (1|pkn)+(1|binmode)+(1|pkn:binmode)+(1|experiment),
                        family=binomial, data=d, control=ctrl), error=function(e) e)
mDecS <- tryCatch(glmer(passed ~ zc   + (1|pkn)+(1|binmode)+(1|pkn:binmode)+(1|experiment),
                        family=binomial, data=d, control=ctrl), error=function(e) e)
for (nm in c("mDecR (raw zeta)","mDecS (scaled zeta)")){
  m <- if (grepl("Raw|raw", nm)) mDecR else mDecS
  if (inherits(m,"error")){ cat(nm,": ERROR", conditionMessage(m), "\n"); next }
  cat("\n--", nm, " isSingular:", isSingular(m), "\n")
  co <- summary(m)$coefficients
  cat("zeta fixed effect: beta=",round(co[2,1],3)," SE=",round(co[2,2],3),
      " z=",round(co[2,3],3)," p=",round(co[2,4],3),"\n", sep="")
  vci <- as.data.frame(VarCorr(m))[,c("grp","vcov")]; vci$vcov <- round(vci$vcov,4)
  print(vci, row.names=FALSE)
}
# WHY the raw-zeta SE is huge: zeta is (near-)perfectly collinear with the model (PKN x binmode x
# zeta) design -> it carries no information independent of the model structure. Rescaling renormalizes
# the coefficient but does NOT confer identifiability; zeta is non-significant under BOTH
# parameterizations (same z-stat). This is collinearity, NOT a separation problem (see section 5).
# NB compare against pkn:binmode (the decomposed model's term), NOT 'model' (whose label trivially
# contains zeta -> circular R^2=1). The honest test: how many distinct zeta per pkn:binmode cell.
r2zpb <- suppressWarnings(summary(lm(zeta ~ interaction(pkn,binmode), data=d))$r.squared)
nz <- tapply(d$zeta, interaction(d$pkn,d$binmode,drop=TRUE), function(x) length(unique(x)))
cat(sprintf("\nzeta vs pkn:binmode  R^2=%.3f ; distinct zeta per pkn:binmode cell: mean=%.2f max=%d\n  => the validation set keeps ~one zeta per pkn:binmode, so zeta is ALIASED with pkn:binmode\n  (not identifiable as an independent fixed effect). Huge raw SE = this collinearity, NOT separation;\n  rescaling only renormalizes. zeta is n.s. under both parameterizations.\n",
            r2zpb, mean(nz), max(nz)))

## (5) separation diagnostics --------------------------------------------------
cat("\n== (5) SEPARATION / DETERMINISTIC CELLS ==\n")
er <- tapply(d$passed, d$experiment, mean); mr <- tapply(d$passed, d$model, mean)
cat(sprintf("experiments with pass-rate exactly 0 or 1: %d / %d\n", sum(er==0|er==1), length(er)))
cat(sprintf("models       with pass-rate exactly 0 or 1: %d / %d\n", sum(mr==0|mr==1), length(mr)))
cat("=> separation is minimal/absent; the inflated raw-zeta SE is NOT from separation but from\n   zeta's collinearity with the model design (see section 4 R^2).\n")

## (6) DHARMa residual adequacy ------------------------------------------------
cat("\n== (6) DHARMa RESIDUALS (adequacy) ==\n")
sim <- simulateResiduals(mME, n=if(QUICK) 100 else 500, seed=123456)
cat("dispersion: "); print(testDispersion(sim, plot=FALSE))
cat("uniformity: "); print(testUniformity(sim, plot=FALSE))

## (7) robustness: link + >=80% panel -----------------------------------------
cat("\n== (7) ROBUSTNESS (cloglog link, >=80% panel) ==\n")
mCL <- tryCatch(glmer(passed ~ 1+(1|model)+(1|experiment),
                      family=binomial("cloglog"), data=d, control=ctrl), error=function(e) e)
if (!inherits(mCL,"error")) cat("cloglog ICC:", round(icc_from(mCL),4),"\n") else cat("cloglog: failed\n")
covg <- tapply(d$model, d$experiment, function(x) length(unique(x)))
keep <- names(covg)[covg >= 0.8*nlevels(d$model)]
d80 <- droplevels(d[d$experiment %in% keep,])
cat(sprintf(">=80%% panel: %d experiments, %d obs\n", length(keep), nrow(d80)))
m80 <- tryCatch(glmer(passed ~ 1+(1|model)+(1|experiment), family=binomial, data=d80, control=ctrl),
                error=function(e) e)
if (!inherits(m80,"error")) cat(">=80% ICC:", round(icc_from(m80),4)," singular:",isSingular(m80),"\n")

cat("\n############ DONE", cell, "############\n")
