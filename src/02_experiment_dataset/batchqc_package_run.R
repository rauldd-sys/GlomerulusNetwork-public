#!/usr/bin/env Rscript
# batchqc_package_run.R
#
# Runs the REAL BatchQC package (v1.17.3, installed into ~/Rlibs) across every
# normalization stage of both pipelines / both datasets:
#   * batchqc_explained_variation() -> authentic batch-vs-condition variance table
#     (cross-validates batchqc_stage_comparison.R's reproduction).
#   * batchQC() -> full interactive HTML report for the raw + corrected endpoints.
#
# Staging is identical to batchqc_stage_comparison.R. All stages are fed to
# BatchQC as already-log matrices (log2cpm_transform = FALSE) on a common
# gene x sample set so only the normalization differs.

.libPaths(c("/users/biocomp/duran/Rlibs", .libPaths()))
suppressPackageStartupMessages({
  library(jsonlite); library(edgeR); library(limma); library(BatchQC)
})
set.seed(1)

ROOT <- "/projects/mending/Raul/GlomerulusNetwork"
DATA <- file.path(ROOT, "data"); CFGD <- file.path(ROOT, "src/02_experiment_dataset/norm_pipeline")
OUT  <- file.path(DATA, "shared", "batchqc"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

read_mat <- function(p) { m <- as.matrix(read.csv(p, check.names = FALSE, row.names = 1)); storage.mode(m) <- "double"; m }
uq_log <- function(counts) {
  counts <- counts[rowSums(counts) > 0, , drop = FALSE]
  uq <- apply(counts, 2, function(x) quantile(x[x > 0], 0.75, names = FALSE))
  norm <- sweep(counts, 2, uq / exp(mean(log(uq))), "/")
  log2(norm + as.numeric(quantile(norm[norm > 0], 0.01, names = FALSE)))
}

stage_data <- function(ds, cfg_file) {
  cfg <- fromJSON(file.path(CFGD, cfg_file), simplifyVector = FALSE)[["uq_combat"]]
  samp <- batch <- cond <- character(0)
  for (e in cfg$experiments) {
    nm <- if (!is.null(e$name)) e$name else e$fname; ct <- unlist(e$ctrl); tr <- unlist(e$treat)
    samp <- c(samp, ct, tr); batch <- c(batch, rep(nm, length(ct) + length(tr)))
    cond <- c(cond, rep("Control", length(ct)), rep("Treated", length(tr)))
  }
  dd  <- file.path(DATA, paste0(ds, "_data"))
  raw <- read_mat(file.path(dd, "raw_counts/combined_raw_counts_matrix.csv"))[, samp, drop = FALSE]; raw[is.na(raw)] <- 0
  cbs <- read_mat(file.path(dd, "combatseq_counts/combined_counts_matrix.csv"))[, samp, drop = FALSE]
  uqc <- read_mat(file.path(dd, "uq_combat_counts/combined_counts_matrix.csv"))[, samp, drop = FALSE]
  # ComBat-seq + qnorm computed with NORDic's OWN quantile_normalize (qnorm pkg, axis=1),
  # the exact pre-binarization step (binarize_experiments). Precomputed in Python; log2 for scale parity.
  qnf <- file.path(DATA, "shared/batchqc/staged", paste0(ds, "_combatseq_qnorm.csv"))
  qn  <- read_mat(qnf)[, samp, drop = FALSE]
  genes <- Reduce(intersect, list(rownames(raw[filterByExpr(raw, group = cond), ]),
                                  rownames(cbs), rownames(uqc), rownames(qn)))
  L <- function(m) cpm(m[genes, , drop = FALSE], log = TRUE, prior.count = 1)
  list(batch = batch, cond = cond, samp = samp, genes = genes, stages = list(
    list(pipe = "raw", stage = "raw",              X = L(raw),                       endpoint = TRUE),
    list(pipe = "A", stage = "ComBat-seq",         X = L(cbs),                       endpoint = FALSE),
    list(pipe = "A", stage = "ComBat-seq+qnorm",   X = log2(qn[genes, , drop = FALSE] + 1), endpoint = TRUE),
    list(pipe = "B", stage = "UQ+log2",            X = uq_log(raw)[genes, , drop = FALSE], endpoint = FALSE),
    list(pipe = "B", stage = "UQ+log2+ComBat",     X = uqc[genes, , drop = FALSE],   endpoint = TRUE)))
}

# cache staged data so we don't reload matrices twice
DS <- list(podocyte = stage_data("podocyte", "experiments_config.json"),
           pec      = stage_data("pec",      "experiments_config_pec.json"))

# ---- PHASE 1: authentic explained-variation for every stage (fast, no Shiny) ----
rows <- list()
for (ds in names(DS)) {
  D <- DS[[ds]]
  cat(sprintf("\n[%s] %d samples, %d genes\n", ds, length(D$samp), length(D$genes)))
  for (s in D$stages) {
    ev  <- batchqc_explained_variation(s$X, condition = D$cond, batch = D$batch)$explained_variation
    cm  <- colMeans(ev); md <- apply(ev, 2, median); cn <- colnames(ev)
    if (ds == "podocyte" && s$stage == "raw") cat("  [explained_variation columns]:", paste(cn, collapse = " | "), "\n")
    # exact-match so "Full (Condition+Batch)" is not mistaken for "Batch"/"Condition"
    bi  <- which(cn == "Batch"); ci <- which(cn == "Condition")
    if (length(bi) != 1) bi <- grep("^Batch$", cn)[1]
    if (length(ci) != 1) ci <- grep("^Condition$", cn)[1]
    # share of total variance carried by PC1 that is batch-aligned (reconciles with prior PCA)
    pc  <- prcomp(t(s$X)); pc1 <- pc$x[, 1]
    pc1_batch_r2 <- summary(lm(pc1 ~ factor(D$batch)))$r.squared
    rows[[length(rows) + 1]] <- data.frame(
      dataset = ds, pipeline = s$pipe, stage = s$stage,
      pkg_var_batch_mean = round(cm[bi], 2), pkg_var_batch_med = round(md[bi], 2),
      pkg_var_cond_mean  = round(cm[ci], 2),
      pc1_pct_total = round(100 * pc$sdev[1]^2 / sum(pc$sdev^2), 1),
      pc1_batch_r2_pct = round(100 * pc1_batch_r2, 1))
    cat(sprintf("  %-18s batch(mean/med)=%.1f/%.1f  cond=%.1f  PC1=%.0f%% (batch-R2 %.0f%%)\n",
                paste(s$pipe, s$stage), cm[bi], md[bi], cm[ci],
                100 * pc$sdev[1]^2 / sum(pc$sdev^2), 100 * pc1_batch_r2))
  }
}
pkg <- do.call(rbind, rows)
write.csv(pkg, file.path(OUT, "batchqc_package_explained_variation.csv"), row.names = FALSE)
cat("\n==== BatchQC package explained-variation (authentic) ====\n"); print(pkg, row.names = FALSE)
cat("\nCSV ->", file.path(OUT, "batchqc_package_explained_variation.csv"), "\n")

# ---- PHASE 2: full HTML reports for raw + corrected endpoints (interactive=FALSE) ----
for (ds in names(DS)) {
  D <- DS[[ds]]
  for (s in D$stages) if (isTRUE(s$endpoint)) {
    rf <- sprintf("report_%s_%s_%s.html", ds, s$pipe, gsub("[^A-Za-z0-9]", "", s$stage))
    ok <- tryCatch({ batchQC(s$X, batch = D$batch, condition = D$cond,
                             report_file = rf, report_dir = OUT, view_report = FALSE,
                             interactive = FALSE, log2cpm_transform = FALSE); TRUE },
                   error = function(e) { cat("   HTML error:", conditionMessage(e), "\n"); FALSE })
    cat("HTML:", rf, if (ok && file.exists(file.path(OUT, rf))) "[ok]" else "[FAILED]", "\n")
  }
}
cat("\nAll outputs in:", OUT, "\n")
