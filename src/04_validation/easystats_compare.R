#!/usr/bin/env Rscript
# Full easystats model-comparison workflow for the validation GLMMs.
# Builds a nested ladder of logistic mixed models and asks, with formal tests, whether
# the PKN / binarization / their interaction explain pass/fail variance BEYOND
# experiment difficulty (the null). Uses {performance} compare_performance +
# test_likelihoodratio and {parameters} model_parameters.
#
#   Rscript easystats_compare.R <pec|pod>
.libPaths(c("/users/biocomp/duran/Rlibs", .libPaths()))
suppressMessages({library(lme4); library(performance); library(parameters)})
args <- commandArgs(trailingOnly = TRUE)
cell <- ifelse(length(args) >= 1, args[1], "pec")
origin <- ifelse(cell == "pec",
                 "/projects/mending/Raul/Sweep_PEC/signfix_matrix",
                 "/projects/mending/Raul/Sweep_Podocyte/signfix_matrix")
d <- read.csv(file.path(origin, sprintf("longtable_%s.csv", cell)), stringsAsFactors = FALSE)
for (col in c("model", "pkn", "binmode", "experiment")) d[[col]] <- factor(d[[col]])
ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 3e5))
G <- function(f) glmer(f, data = d, family = binomial, control = ctrl)

cat(sprintf("############ %s — easystats nested-model comparison (obs=%d) ############\n",
            toupper(cell), nrow(d)))

m_exp    <- G(passed ~ 1 + (1 | experiment))                                  # NULL: experiment only
m_pkn    <- G(passed ~ 1 + (1 | pkn) + (1 | experiment))
m_bin    <- G(passed ~ 1 + (1 | binmode) + (1 | experiment))
m_model  <- G(passed ~ 1 + (1 | model) + (1 | experiment))                    # PKN x binmode combo
m_decomp <- G(passed ~ 1 + zeta + (1 | pkn) + (1 | binmode) + (1 | pkn:binmode) + (1 | experiment))

cat("\n=== compare_performance (AIC/BIC/R2/ICC/RMSE + Akaike weights; lower IC = better) ===\n")
cp <- compare_performance(m_exp, m_pkn, m_bin, m_model, m_decomp,
                          metrics = c("AIC", "BIC", "R2", "ICC", "RMSE"), rank = TRUE)
print(as.data.frame(cp), digits = 3)

cat("\n=== test_likelihoodratio: does each factor improve on the experiment-only null? ===\n")
cat("(random-effect variance tested at the boundary => reported p is CONSERVATIVE; ~halve it)\n")
for (nm in c("pkn", "bin", "model", "decomp")) {
  mm <- get(paste0("m_", nm))
  lr <- tryCatch(test_likelihoodratio(m_exp, mm), error = function(e) NULL)
  if (!is.null(lr)) { cat(sprintf("\n-- null vs +%s --\n", nm)); print(as.data.frame(lr), digits = 4) }
}

cat("\n=== model_parameters: decomposed model (random-effect SDs + zeta fixed effect, 95% CI) ===\n")
print(model_parameters(m_decomp, effects = "all"), digits = 3)

cat(sprintf("\nbest model by AIC: %s | by BIC: %s\n",
            as.character(cp$Name[which.min(cp$AIC)]), as.character(cp$Name[which.min(cp$BIC)])))
