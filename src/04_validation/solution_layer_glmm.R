#!/usr/bin/env Rscript
# Solution-layer variance decomposition: within ONE inferred model (fixed PKN x binmode x zeta),
# the 100 BONESIS solutions are EACH validated across the experiment panel. Decompose pass variance
# into experiment difficulty vs BETWEEN-SOLUTION variance. Within a model, solution x experiment is
# CROSSED (every solution is scored on the shared panel; verified: each solution spans many
# experiments, POD 14-29/31, PEC 8-14/14), so the correct random-effect form is the crossed model:
#   passed ~ 1 + (1|Exp) + (1|sol_idx)    # NOT (1|Exp/sol_idx): solutions are not nested in Exp
# (Across DIFFERENT binarizations solutions are not shared, so a solution x binarization interaction
#  would be non-identifiable; hence per-config fits, not pooled.)
# A near-zero solution ICC => solutions are interchangeable W.R.T. validation PASS RATE (this alone
# does NOT prove identical topology/predictions -- scope any interchangeability claim to pass rate).
#   Rscript solution_layer_glmm.R
.libPaths(c("/users/biocomp/duran/Rlibs", .libPaths()))
suppressMessages(library(lme4))
ctrl <- glmerControl(optimizer="bobyqa", optCtrl=list(maxfun=3e5))
dir <- "/projects/mending/Raul/GlomerulusNetwork/figures/solution_space_validation"
configs <- c("POD_raw","POD_combatseq","PEC_raw","PEC_combatseq")
icc_grp <- function(fit,g){ vc<-as.data.frame(VarCorr(fit)); v<-setNames(vc$vcov,vc$grp); v[g]/(sum(v)+pi^2/3) }

for (cfg in configs){
  f <- file.path(dir, sprintf("%s_per_exp.csv", cfg))
  if (!file.exists(f)){ cat(cfg,": missing\n"); next }
  d <- read.csv(f, stringsAsFactors=FALSE)
  d <- d[d$Status %in% c("PASS","FAIL"),]              # scorable only (drop Skipped_NaN)
  d$passed <- as.integer(d$Status=="PASS")
  d$Exp <- factor(d$Exp); d$sol_idx <- factor(d$sol_idx)
  cat(sprintf("\n==== %s : obs=%d  solutions=%d  experiments=%d  pass-rate=%.3f ====\n",
              cfg, nrow(d), nlevels(d$sol_idx), nlevels(d$Exp), mean(d$passed)))
  m  <- tryCatch(glmer(passed ~ 1 + (1|Exp) + (1|sol_idx), family=binomial, data=d, control=ctrl),
                 error=function(e) e)
  if (inherits(m,"error")){ cat("  fit error:", conditionMessage(m),"\n"); next }
  cat(sprintf("  experiment ICC = %.4f   solution ICC = %.4f   singular=%s\n",
              icc_grp(m,"Exp"), icc_grp(m,"sol_idx"), isSingular(m)))
  vc <- as.data.frame(VarCorr(m)); cat("  variance: ",
      paste(sprintf("%s=%.4f", vc$grp, vc$vcov), collapse="  "), "\n")
  # LRT for the solution random effect (conservative at the 0 boundary)
  m0 <- tryCatch(glmer(passed ~ 1 + (1|Exp), family=binomial, data=d, control=ctrl),
                 error=function(e) e)
  if (!inherits(m0,"error")){
    a <- anova(m0, m); praw <- a$`Pr(>Chisq)`[2]
    cat(sprintf("  LRT solution RE: Chisq=%.3f df=%d  p_raw=%.4f  p_mixture(0.5X0+0.5X1)=%.4f\n",
        a$Chisq[2], a$Df[2], praw, praw/2))
  }
}
cat("\n#### DONE solution-layer ####\n")
