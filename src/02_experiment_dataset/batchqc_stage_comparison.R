#!/usr/bin/env Rscript
# batchqc_stage_comparison.R
#
# BatchQC-style batch-effect diagnostics across the normalization stages of both
# inference pipelines, for both the podocyte and PEC datasets.
#
# The BatchQC package itself is not installable on this host (the wejlab rewrite
# needs R >= 4.5; the older Bioconductor build pulls archived / Bioc-unreachable
# deps). So we reproduce BatchQC's actual quantitative diagnostics with the
# already-installed sva/limma/edgeR stack:
#
#   * gPCA delta statistic (Reese et al. 2013, Bioinformatics) + permutation
#     p-value  -- BatchQC's headline single-number batch-strength metric.
#   * Explained variation: per-gene R^2 attributable to batch vs to condition
#     (BatchQC's batchqc_explained_variation).
#   * Batch significance: % genes whose batch term is significant AFTER
#     adjusting for condition (per-gene nested F-test).
#   * PCA scatter coloured by batch / shaped by condition, per stage.
#
# batch     = experiment / GEO series (4 for podocyte, 2 for PEC)
# condition = Control vs Treated (crossed within every batch -> estimable;
#             this is why BatchQC's linear models are NOT rank-deficient here,
#             which is almost certainly why the Shiny app kept failing).
#
# Pipeline A (ComBat-seq branch):  raw -> ComBat-seq -> ComBat-seq + quantile-norm
# Pipeline B (UQ branch, Johnson & Krishnan 2022):
#                                  raw -> UQ + log2(x+pseudo) -> + ComBat
#
# All stages are evaluated on the SAME gene x sample set so only the values move.

suppressPackageStartupMessages({
  library(jsonlite); library(edgeR); library(limma)
  library(ggplot2);  library(matrixStats)
})

ROOT <- "/projects/mending/Raul/GlomerulusNetwork"
DATA <- file.path(ROOT, "data")
CFGD <- file.path(ROOT, "src/02_experiment_dataset/norm_pipeline")
set.seed(1)

# ----------------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------------
read_mat <- function(path) {
  df <- read.csv(path, check.names = FALSE, row.names = 1)
  m <- as.matrix(df); storage.mode(m) <- "double"; m
}

# UQ -> log2(x+pseudo) exactly as norm_pipeline/uq_combat_normalize.R (pre-ComBat)
uq_log <- function(counts) {
  counts <- counts[rowSums(counts) > 0, , drop = FALSE]
  uq <- apply(counts, 2, function(x) quantile(x[x > 0], 0.75, names = FALSE))
  sf <- uq / exp(mean(log(uq)))
  norm <- sweep(counts, 2, sf, "/")
  pseudo <- as.numeric(quantile(norm[norm > 0], 0.01, names = FALSE))
  log2(norm + pseudo)
}

# gPCA delta statistic (Reese 2013) + permutation p-value
gpca <- function(Xgs, batch, nperm = 1000) {
  X <- t(Xgs)                                   # samples x genes
  X <- scale(X, center = TRUE, scale = FALSE)   # mean-centre each gene
  X[is.na(X)] <- 0
  Y  <- model.matrix(~ -1 + factor(batch))
  v1 <- svd(X, nu = 1, nv = 1)$v[, 1]           # unguided PC1 loading
  gd <- svd(crossprod(X, Y))$u[, 1]             # batch-guided PC1 loading
  var_u <- sum((X %*% v1)^2)
  var_g <- sum((X %*% gd)^2)
  delta <- var_g / var_u
  perm <- replicate(nperm, {
    Yp  <- model.matrix(~ -1 + factor(sample(batch)))
    gdp <- svd(crossprod(X, Yp))$u[, 1]
    sum((X %*% gdp)^2) / var_u
  })
  list(delta = delta,
       frac_batch_var = var_g / sum(X^2),       # share of total variance in guided PC1
       pval = (1 + sum(perm >= delta)) / (nperm + 1))
}

# per-gene R^2 (batch / condition) + batch significance after adjusting for condition
explained <- function(Xgs, batch, cond) {
  Y  <- t(Xgs)                                  # samples x genes
  n  <- nrow(Y)
  Db <- model.matrix(~ factor(batch))
  Dc <- model.matrix(~ factor(cond))
  Df <- model.matrix(~ factor(cond) + factor(batch))
  sst <- colSums(scale(Y, center = TRUE, scale = FALSE)^2)
  ssr <- function(D) colSums((Y - D %*% qr.solve(crossprod(D), t(D)) %*% Y)^2)
  r2  <- function(D) 1 - ssr(D) / sst
  r2b <- r2(Db); r2c <- r2(Dc)
  # nested F: does batch explain variance beyond condition?
  ssr_c <- ssr(Dc); ssr_f <- ssr(Df)
  df1 <- ncol(Df) - ncol(Dc); df2 <- n - ncol(Df)
  Fst <- ((ssr_c - ssr_f) / df1) / (ssr_f / df2)
  p   <- pf(Fst, df1, df2, lower.tail = FALSE)
  list(r2_batch = r2b, r2_cond = r2c,
       pct_batch_sig    = 100 * mean(p < 0.05, na.rm = TRUE),
       pct_batch_sig_bh = 100 * mean(p.adjust(p, "BH") < 0.05, na.rm = TRUE))
}

# ----------------------------------------------------------------------------
# per-dataset driver
# ----------------------------------------------------------------------------
run_dataset <- function(ds, cfg_file) {
  cfg <- fromJSON(file.path(CFGD, cfg_file), simplifyVector = FALSE)[["uq_combat"]]
  exps <- cfg$experiments
  samp <- batch <- cond <- character(0)
  for (e in exps) {
    nm <- if (!is.null(e$name)) e$name else e$fname
    ct <- unlist(e$ctrl); tr <- unlist(e$treat)
    samp  <- c(samp, ct, tr)
    batch <- c(batch, rep(nm, length(ct) + length(tr)))
    cond  <- c(cond, rep("Control", length(ct)), rep("Treated", length(tr)))
  }
  names(batch) <- names(cond) <- samp
  dd <- file.path(DATA, paste0(ds, "_data"))

  raw <- read_mat(file.path(dd, "raw_counts/combined_raw_counts_matrix.csv"))[, samp, drop = FALSE]
  raw[is.na(raw)] <- 0
  cbs <- read_mat(file.path(dd, "combatseq_counts/combined_counts_matrix.csv"))[, samp, drop = FALSE]
  uqc <- read_mat(file.path(dd, "uq_combat_counts/combined_counts_matrix.csv"))[, samp, drop = FALSE]
  # NORDic's actual pre-binarization qnorm of the ComBat-seq counts (precomputed in Python)
  qn  <- read_mat(file.path(DATA, "shared/batchqc/staged", paste0(ds, "_combatseq_qnorm.csv")))[, samp, drop = FALSE]

  keep  <- filterByExpr(raw, group = cond)            # expression filter on raw
  rawf  <- raw[keep, , drop = FALSE]
  genes <- Reduce(intersect, list(rownames(rawf), rownames(cbs), rownames(uqc), rownames(qn)))
  message(sprintf("[%s] %d samples, %d batches, common genes = %d",
                  ds, length(samp), length(unique(batch)), length(genes)))

  lcpm <- function(m) cpm(m[genes, , drop = FALSE], log = TRUE, prior.count = 1)
  stages <- list(
    list(pipe = "A_combatseq", ord = 0, stage = "raw",
         X = lcpm(raw)),
    list(pipe = "A_combatseq", ord = 1, stage = "ComBat-seq",
         X = lcpm(cbs)),
    list(pipe = "A_combatseq", ord = 2, stage = "ComBat-seq + qnorm",
         X = log2(qn[genes, , drop = FALSE] + 1)),   # NORDic qnorm of ComBat-seq counts
    list(pipe = "B_uq",        ord = 0, stage = "raw",
         X = lcpm(raw)),
    list(pipe = "B_uq",        ord = 1, stage = "UQ + log2",
         X = uq_log(raw)[genes, , drop = FALSE]),
    list(pipe = "B_uq",        ord = 2, stage = "UQ + log2 + ComBat",
         X = uqc[genes, , drop = FALSE])
  )

  rows <- list(); pcadf <- list()
  for (s in stages) {
    X <- s$X[, samp, drop = FALSE]
    g <- gpca(X, batch); ev <- explained(X, batch, cond)
    rows[[length(rows) + 1]] <- data.frame(
      dataset = ds, pipeline = s$pipe, order = s$ord, stage = s$stage,
      n_genes = nrow(X), n_samples = ncol(X), n_batches = length(unique(batch)),
      gpca_delta = round(g$delta, 4), gpca_pval = round(g$pval, 4),
      gpca_frac_batchvar = round(100 * g$frac_batch_var, 2),
      var_batch_mean_pct  = round(100 * mean(ev$r2_batch), 2),
      var_batch_med_pct   = round(100 * median(ev$r2_batch), 2),
      var_cond_mean_pct   = round(100 * mean(ev$r2_cond), 2),
      pct_genes_batch_sig = round(ev$pct_batch_sig, 1),
      pct_genes_batch_sig_BH = round(ev$pct_batch_sig_bh, 1))
    pc <- prcomp(t(X), scale. = FALSE)
    ve <- 100 * (pc$sdev^2) / sum(pc$sdev^2)
    pcadf[[length(pcadf) + 1]] <- data.frame(
      sample = colnames(X), batch = batch[colnames(X)], cond = cond[colnames(X)],
      PC1 = pc$x[, 1], PC2 = pc$x[, 2],
      facet = sprintf("%s | %s", s$pipe, s$stage),
      order = s$pipe == "A_combatseq", so = paste(s$pipe, s$ord),
      pc1v = round(ve[1]), pc2v = round(ve[2]))
  }
  list(summary = do.call(rbind, rows), pca = do.call(rbind, pcadf))
}

# ----------------------------------------------------------------------------
# run
# ----------------------------------------------------------------------------
res_pod <- run_dataset("podocyte", "experiments_config.json")
res_pec <- run_dataset("pec",      "experiments_config_pec.json")
summary_all <- rbind(res_pod$summary, res_pec$summary)

outdir <- file.path(DATA, "shared", "batchqc")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
write.csv(summary_all, file.path(outdir, "batchqc_stage_summary.csv"), row.names = FALSE)

cat("\n================ BatchQC stage comparison ================\n")
print(summary_all, row.names = FALSE)
cat("\nKey: gpca_delta in (0,1], higher = stronger batch (1 = batch fully drives PC1);\n",
    "gpca_pval = permutation p (small = significant batch separation);\n",
    "var_batch_*_pct = mean/median per-gene variance explained by batch;\n",
    "pct_genes_batch_sig_BH = %% genes with FDR-sig batch effect beyond condition.\n", sep = "")

# headline barplots: gPCA delta + %var(batch) across stages, both datasets/pipelines
plotdf <- summary_all
plotdf$stage <- factor(plotdf$stage, levels = unique(summary_all$stage[order(summary_all$order)]))
plotdf$panel <- paste(plotdf$dataset, plotdf$pipeline)
p1 <- ggplot(plotdf, aes(stage, gpca_delta, fill = pipeline)) +
  geom_col() + facet_wrap(~ dataset + pipeline, scales = "free_x", ncol = 2) +
  geom_text(aes(label = sprintf("%.2f\np=%.3f", gpca_delta, gpca_pval)), vjust = -0.2, size = 2.7) +
  ylim(0, 1.08) + labs(title = "gPCA batch-effect delta across normalization stages",
                       y = "gPCA delta (1 = batch dominates)", x = NULL) +
  theme_bw() + theme(axis.text.x = element_text(angle = 20, hjust = 1), legend.position = "none")
ggsave(file.path(outdir, "gpca_delta_by_stage.png"), p1, width = 9, height = 7, dpi = 130)

p2 <- ggplot(plotdf, aes(stage, var_batch_mean_pct, fill = pipeline)) +
  geom_col() + facet_wrap(~ dataset + pipeline, scales = "free_x", ncol = 2) +
  geom_text(aes(label = sprintf("%.1f%%", var_batch_mean_pct)), vjust = -0.2, size = 2.8) +
  labs(title = "Mean per-gene variance explained by batch across stages",
       y = "mean variance explained by batch (%)", x = NULL) +
  theme_bw() + theme(axis.text.x = element_text(angle = 20, hjust = 1), legend.position = "none")
ggsave(file.path(outdir, "var_batch_by_stage.png"), p2, width = 9, height = 7, dpi = 130)

# PCA grids
for (r in list(res_pod, res_pec)) {
  ds <- r$summary$dataset[1]
  d  <- r$pca
  d$facet <- factor(d$facet, levels = unique(d$facet[order(d$so)]))
  pp <- ggplot(d, aes(PC1, PC2, colour = batch, shape = cond)) +
    geom_point(size = 2.4, alpha = 0.9) +
    facet_wrap(~ facet, scales = "free", ncol = 3) +
    labs(title = sprintf("%s: PCA by stage (colour = batch, shape = condition)", ds)) +
    theme_bw() + theme(legend.position = "bottom", strip.text = element_text(size = 7))
  ggsave(file.path(outdir, sprintf("pca_grid_%s.png", ds)), pp, width = 11, height = 7.5, dpi = 120)
}

cat("\nOutputs written to:", outdir, "\n")
