#!/usr/bin/env Rscript
# Variance-decomposed logistic GLMM: partition pass/fail variance into PKN choice,
# binarization choice, their interaction, and experiment difficulty; adjust for the
# binarization threshold zeta as a fixed covariate (zeta is collinear with the
# PKN x binmode combo in the selected set, so it can only enter as a linear trend).
#
#   passed ~ 1 + zeta + (1|pkn) + (1|binmode) + (1|pkn:binmode) + (1|experiment)
#
# Fitted twice: (A) FULL scorable set, (B) the >=80% comparable panel — to see whether
# the fixed-panel filter sharpens model discriminability. Ranks best PKN / best binmode
# via BLUPs.  Rscript glmer_decomposed.R <pec|pod>
suppressMessages(library(lme4))
args <- commandArgs(trailingOnly = TRUE)
cell <- ifelse(length(args) >= 1, args[1], "pec")
origin <- ifelse(cell == "pec",
                 "/projects/mending/Raul/Sweep_PEC/signfix_matrix",
                 "/projects/mending/Raul/Sweep_Podocyte/signfix_matrix")
d <- read.csv(file.path(origin, sprintf("longtable_%s.csv", cell)), stringsAsFactors = FALSE)
for (col in c("pkn", "binmode", "experiment")) d[[col]] <- factor(d[[col]])
M <- nlevels(factor(d$model))
cov <- tapply(d$model, d$experiment, function(x) length(unique(x)))
panel <- names(cov)[cov >= 0.80 * M]

fit_report <- function(dat, label) {
  cat(sprintf("\n================ %s : %s  (obs=%d, models=%d, experiments=%d) ================\n",
              toupper(cell), label, nrow(dat), length(unique(dat$model)),
              nlevels(droplevels(factor(dat$experiment)))))
  m <- glmer(passed ~ 1 + zeta + (1 | pkn) + (1 | binmode) + (1 | pkn:binmode) + (1 | experiment),
             data = dat, family = binomial,
             control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 3e5)))
  vc <- as.data.frame(VarCorr(m))
  v <- setNames(vc$vcov, vc$grp); resid <- pi^2 / 3
  tot <- sum(v) + resid
  cat("Variance partition (% of total, logit scale):\n")
  for (g in c("pkn", "binmode", "pkn:binmode", "experiment"))
    if (!is.na(v[g])) cat(sprintf("  %-13s %6.1f%%   (var=%.3f)\n", g, 100 * v[g] / tot, v[g]))
  cat(sprintf("  %-13s %6.1f%%\n", "residual", 100 * resid / tot))
  disc <- sum(v[c("pkn", "binmode", "pkn:binmode")], na.rm = TRUE) / tot
  cat(sprintf("  -> model discriminability (PKN+binmode+interaction) = %.1f%% of variance\n", 100 * disc))
  co <- summary(m)$coefficients
  cat(sprintf("  zeta fixed effect: beta=%.2f  SE=%.2f  z=%.2f  p=%.3f  %s\n",
              co["zeta", 1], co["zeta", 2], co["zeta", 3], co["zeta", 4],
              ifelse(co["zeta", 4] < 0.05, "(significant zeta trend!)", "(no zeta confound)")))
  re_pkn <- ranef(m)$pkn; re_bin <- ranef(m)$binmode
  cat("  best PKNs (BLUP):    ",
      paste(sprintf("%s=%.2f", rownames(re_pkn)[order(-re_pkn[,1])][1:min(4,nrow(re_pkn))],
                    sort(re_pkn[,1], decreasing = TRUE)[1:min(4,nrow(re_pkn))]), collapse = "  "), "\n")
  cat("  best binmodes (BLUP):",
      paste(sprintf("%s=%.2f", rownames(re_bin)[order(-re_bin[,1])],
                    sort(re_bin[,1], decreasing = TRUE)), collapse = "  "), "\n")
  invisible(m)
}

fit_report(d, "A) FULL scorable set")
fit_report(d[d$experiment %in% panel, ], sprintf("B) >=80%% panel (%d experiments)", length(panel)))
