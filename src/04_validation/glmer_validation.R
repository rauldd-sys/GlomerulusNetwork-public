#!/usr/bin/env Rscript
# Crossed-random-effects logistic GLMM for the validation comparison (frequentist, lme4).
#   passed ~ 1 + (1 | model) + (1 | experiment)
# Models ranked by their shrunken random-intercept BLUPs (conditional modes) — the
# separation-robust ranking. Reports variance components + ICCs. Reads the long table
# exported by mixed_model_validation.py.
#
#   Rscript glmer_validation.R <pec|pod>
suppressMessages(library(lme4))
args <- commandArgs(trailingOnly = TRUE)
cell <- ifelse(length(args) >= 1, args[1], "pec")
origin <- ifelse(cell == "pec",
                 "/projects/mending/Raul/Sweep_PEC/signfix_matrix",
                 "/projects/mending/Raul/Sweep_Podocyte/signfix_matrix")
d <- read.csv(file.path(origin, sprintf("longtable_%s.csv", cell)),
              stringsAsFactors = FALSE)
d$model <- factor(d$model); d$experiment <- factor(d$experiment)
cat(sprintf("### %s glmer  passed ~ 1 + (1|model) + (1|experiment)\n", toupper(cell)))
cat(sprintf("obs=%d  models=%d  experiments=%d\n",
            nrow(d), nlevels(d$model), nlevels(d$experiment)))

m <- glmer(passed ~ 1 + (1 | model) + (1 | experiment),
           data = d, family = binomial,
           control = glmerControl(optimizer = "bobyqa",
                                   optCtrl = list(maxfun = 2e5)))

vc <- as.data.frame(VarCorr(m))
sd_model <- vc$sdcor[vc$grp == "model"]
sd_exp   <- vc$sdcor[vc$grp == "experiment"]
v_model <- sd_model^2; v_exp <- sd_exp^2; v_resid <- pi^2 / 3
cat(sprintf("\nVariance components (logit scale):\n  model SD=%.3f  experiment SD=%.3f\n",
            sd_model, sd_exp))
cat(sprintf("  experiment ICC = %.3f   model ICC = %.3f   (residual = pi^2/3)\n",
            v_exp / (v_model + v_exp + v_resid),
            v_model / (v_model + v_exp + v_resid)))
cat(sprintf("  grand-mean intercept (logit) = %.3f  (=> baseline pass prob %.3f)\n",
            fixef(m)[1], plogis(fixef(m)[1])))

re <- ranef(m, condVar = TRUE)$model
pv <- attr(re, "postVar")
csd <- sqrt(pv[1, 1, ])
blup <- data.frame(model = rownames(re), blup = re[, 1], cond_sd = csd)
blup$pass_prob <- plogis(fixef(m)[1] + blup$blup)
blup <- blup[order(-blup$blup), ]
cat("\nTop 15 models by shrunken random intercept (BLUP, conditional mode):\n")
print(head(blup, 15), row.names = FALSE, digits = 3)

out <- file.path(origin, sprintf("GLMER_%s.tsv", cell))
write.table(blup, out, sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("\nwrote %s\n", out))
