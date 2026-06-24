#!/usr/bin/env Rscript
# Model diagnostics for the validation GLMMs via easystats {performance}:
# Nakagawa marginal/conditional R2, per-group ICC, singularity, overdispersion.
# Validates the crossed-random ranking model and the variance-decomposition model.
#   Rscript performance_check.R <pec|pod>
.libPaths(c("/users/biocomp/duran/Rlibs", .libPaths()))
suppressMessages({library(lme4); library(performance)})
args <- commandArgs(trailingOnly = TRUE)
cell <- ifelse(length(args) >= 1, args[1], "pec")
origin <- ifelse(cell == "pec",
                 "/projects/mending/Raul/Sweep_PEC/signfix_matrix",
                 "/projects/mending/Raul/Sweep_Podocyte/signfix_matrix")
d <- read.csv(file.path(origin, sprintf("longtable_%s.csv", cell)), stringsAsFactors = FALSE)
for (col in c("model", "pkn", "binmode", "experiment")) d[[col]] <- factor(d[[col]])
ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 3e5))

diag1 <- function(m, label) {
  cat(sprintf("\n========== %s :: %s ==========\n", toupper(cell), label))
  cat("  Nakagawa R2 (marginal = fixed only; conditional = fixed+random):\n")
  print(tryCatch(r2_nakagawa(m), error = function(e) conditionMessage(e)))
  cat("  ICC (overall + by random-effect group):\n")
  print(tryCatch(icc(m, by_group = TRUE), error = function(e) conditionMessage(e)))
  cat(sprintf("  singular fit: %s\n", check_singularity(m)))
  od <- tryCatch(check_overdispersion(m), error = function(e) NULL)
  if (!is.null(od)) print(od)
  cat("  model_performance (AIC / BIC / R2 / ICC / RMSE):\n")
  print(tryCatch(as.data.frame(model_performance(m)), error = function(e) conditionMessage(e)))
}

# (1) crossed-random ranking model
m1 <- glmer(passed ~ 1 + (1 | model) + (1 | experiment), data = d, family = binomial, control = ctrl)
diag1(m1, "ranking GLMM  passed ~ 1 + (1|model) + (1|experiment)")

# (2) variance-decomposition model (+ zeta covariate)
m2 <- glmer(passed ~ 1 + zeta + (1 | pkn) + (1 | binmode) + (1 | pkn:binmode) + (1 | experiment),
            data = d, family = binomial, control = ctrl)
diag1(m2, "decomposed GLMM  + zeta + (1|pkn)+(1|binmode)+(1|pkn:binmode)+(1|experiment)")
cat(sprintf("\n  collinearity (decomposed, zeta): %s\n",
            tryCatch({ vc <- check_collinearity(m2); paste(capture.output(print(vc)), collapse=" ") },
                     error = function(e) "n/a (single fixed predictor)")))
