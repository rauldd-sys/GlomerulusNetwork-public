#!/usr/bin/env Rscript
# uq_combat_normalize.R
#
# Co-expression-network normalization recipe (Johnson & Krishnan 2022,
# "Robust normalization and transformation techniques for constructing gene
# coexpression networks from RNA-seq data", Genome Biology), applied to the
# merged raw-count matrix:
#
#   raw counts
#     -> Upper-Quartile (UQ) per-sample scaling          (Bullard et al. 2010)
#     -> log2(x + pseudo), pseudo = 1% percentile of non-zero normalized values
#     -> ComBat batch correction (sva, NOT ComBat-seq; operates on log scale)
#
# Batch = experiment id; biological signal (control vs treated) is preserved
# via the ComBat model matrix so the correction only removes between-experiment
# technical effects. Genes constant within a batch (zero variance) cannot be
# ComBat-corrected and are re-attached uncorrected (mirrors combatseq.R rescue),
# so perturbed/force-keep genes always survive.
#
# Outputs:
#   - output_counts : combined UQ+ComBat matrix (Gene x Sample)  -> pooled corr
#   - output_dir/<fname> : one per-experiment split (Gene x Sample) -> per-exp corr + binarization
#
# Usage:
#   Rscript uq_combat_normalize.R experiments_config.json            # podocyte
#   Rscript uq_combat_normalize.R experiments_config_pec.json        # PEC

suppressPackageStartupMessages({
  library(jsonlite)
  library(readr)
  library(dplyr)
  library(tibble)
  library(sva)
})

# Write a Gene x Sample matrix as a combined CSV + one per-experiment split CSV,
# using the same naming/format as the UQ+ComBat outputs. Shared by all three
# normalization stages (UQ-only, UQ+log, UQ+log+ComBat).
write_matrix_outputs <- function(mat, combined_path, split_dir, experiments, label) {
  dir.create(dirname(combined_path), showWarnings = FALSE, recursive = TRUE)
  as.data.frame(mat) %>%
    rownames_to_column("Gene") %>%
    write_csv(combined_path)
  message(sprintf("[%s] combined matrix -> %s", label, combined_path))
  dir.create(split_dir, showWarnings = FALSE, recursive = TRUE)
  for (exp in experiments) {
    samples <- c(unlist(exp$ctrl, use.names = FALSE), unlist(exp$treat, use.names = FALSE))
    as.data.frame(mat[, samples, drop = FALSE]) %>%
      rownames_to_column("Gene") %>%
      write_csv(file.path(split_dir, exp$fname))
  }
  message(sprintf("[%s] %d per-experiment splits -> %s", label, length(experiments), split_dir))
}

args <- commandArgs(trailingOnly = TRUE)
cfg_path <- if (length(args) >= 1) args[1] else "experiments_config.json"
section  <- if (length(args) >= 2) args[2] else "uq_combat"
if (!file.exists(cfg_path)) stop("Config not found: ", cfg_path)

cfg <- fromJSON(cfg_path, simplifyVector = FALSE)
uq_cfg <- cfg[[section]]
if (is.null(uq_cfg)) stop("Config section not found: ", section)

experiments   <- uq_cfg$experiments
input_counts  <- uq_cfg$input_counts
output_counts <- uq_cfg$output_counts
output_dir    <- uq_cfg$output_dir
force_keep    <- unlist(uq_cfg$force_keep_genes, use.names = FALSE)
if (is.null(experiments)) stop("No experiments in section ", section)

# Derive the intermediate-stage output paths from the UQ+ComBat ones, so the
# pipeline also emits the pre-ComBat bases the sweep needs:
#   uq_counts*      = UQ only (pre-log, pre-ComBat)
#   uq_log_counts*  = UQ + log2 (pre-ComBat)
# Both as combined matrix + per-experiment splits, mirroring uq_combat_counts*.
uq_counts_path    <- gsub("uq_combat_counts", "uq_counts",     output_counts)
uq_split_dir      <- gsub("uq_combat_counts", "uq_counts",     output_dir)
uqlog_counts_path <- gsub("uq_combat_counts", "uq_log_counts", output_counts)
uqlog_split_dir   <- gsub("uq_combat_counts", "uq_log_counts", output_dir)

# =============================================================================
# LOAD raw counts, restrict to experiment samples
# =============================================================================
message("Reading: ", input_counts)
counts_mat <- read_csv(input_counts, show_col_types = FALSE) %>%
  column_to_rownames("Gene") %>%
  as.matrix()
storage.mode(counts_mat) <- "double"
counts_mat[is.na(counts_mat)] <- 0

all_ctrl  <- unlist(lapply(experiments, function(e) unlist(e$ctrl,  use.names = FALSE)), use.names = FALSE)
all_treat <- unlist(lapply(experiments, function(e) unlist(e$treat, use.names = FALSE)), use.names = FALSE)
all_samps <- c(all_ctrl, all_treat)

missing_samps <- setdiff(all_samps, colnames(counts_mat))
if (length(missing_samps) > 0) {
  stop("Samples in experiments not found in matrix: ", paste(missing_samps, collapse = ", "))
}
counts_ordered <- counts_mat[, all_samps, drop = FALSE]
# Drop genes that are zero in every sample (no signal, would break UQ/log/ComBat).
counts_ordered <- counts_ordered[rowSums(counts_ordered) > 0, , drop = FALSE]
message(sprintf("Matrix: %d genes x %d samples", nrow(counts_ordered), ncol(counts_ordered)))

# =============================================================================
# STEP 1 — Upper-Quartile (UQ) normalization  (Bullard et al. 2010)
# Scale each sample by the 75th percentile of its NON-ZERO counts, centered on
# the geometric mean of those quartiles so the matrix stays on a count-like scale.
# =============================================================================
uq <- apply(counts_ordered, 2, function(x) stats::quantile(x[x > 0], 0.75, names = FALSE))
if (any(!is.finite(uq) | uq <= 0)) stop("Non-positive upper quartile for sample(s): ",
                                        paste(names(uq)[!is.finite(uq) | uq <= 0], collapse = ", "))
size_factor <- uq / exp(mean(log(uq)))          # geometric-mean centering
norm_mat <- sweep(counts_ordered, 2, size_factor, "/")
message(sprintf("UQ done. upper-quartiles: %s",
        paste(names(uq), round(uq, 1), sep = "=", collapse = ", ")))

# =============================================================================
# STEP 2 — log2 transform with paper-defined pseudo-count
# pseudo = 1% percentile of NON-ZERO values of the UQ-normalized matrix.
# =============================================================================
nz <- norm_mat[norm_mat > 0]
pseudo <- as.numeric(stats::quantile(nz, 0.01, names = FALSE))
log_mat <- log2(norm_mat + pseudo)
message(sprintf("log2(x + pseudo) with pseudo = %.4g (1%% pct of non-zero UQ values)", pseudo))

# Emit the two pre-ComBat bases (UQ-only, UQ+log) for the sweep's binarization
# modes 3/4 and the UQ-no-ComBat PKN. ComBat-corrected output is written below.
write_matrix_outputs(norm_mat, uq_counts_path,    uq_split_dir,    experiments, "UQ")
write_matrix_outputs(log_mat,  uqlog_counts_path, uqlog_split_dir, experiments, "UQ+log2")

# =============================================================================
# STEP 3 — ComBat batch correction (batch = experiment, preserve condition)
# =============================================================================
batch_vec <- rep(NA_integer_, length(all_samps)); names(batch_vec) <- all_samps
for (i in seq_along(experiments)) {
  exp <- experiments[[i]]
  exp_samples <- c(unlist(exp$ctrl, use.names = FALSE), unlist(exp$treat, use.names = FALSE))
  batch_vec[exp_samples] <- i
}
if (any(is.na(batch_vec))) stop("Batch assignment incomplete")
batch_fac <- factor(batch_vec, levels = seq_along(experiments))   # ComBat keys off nlevels()
group_vec <- factor(ifelse(all_samps %in% all_ctrl, "Control", "Experiment"),
                    levels = c("Control", "Experiment"))
# mod carries ONLY the biological covariate (control vs treated). ComBat strips
# the all-ones intercept automatically and errors if mod is confounded with
# batch; control/treated is balanced WITHIN each experiment-batch so groupExperiment
# stays estimable (design rank = n.batch + 1). Species is NOT added: it is
# perfectly confounded with batch (one experiment per species) and would error.
mod <- model.matrix(~ group_vec)

# ComBat needs finite, non-zero within-batch variance for every gene.
var_ok_by_batch <- lapply(seq_along(experiments), function(i) {
  cols <- names(batch_vec)[batch_vec == i]
  apply(log_mat[, cols, drop = FALSE], 1, function(x) stats::sd(x) > 0 & all(is.finite(x)))
})
combat_ok <- Reduce(`&`, var_ok_by_batch)
present_any <- rowSums(counts_ordered > 0) > 0   # already true (all-zero dropped)
is_forced <- rownames(log_mat) %in% force_keep
save_mask <- (!combat_ok) & (present_any | is_forced)

combat_input   <- log_mat[combat_ok, , drop = FALSE]
rescued_counts <- log_mat[save_mask, , drop = FALSE]
message(sprintf("ComBat input: %d genes. Rescued (zero within-batch variance / forced): %d",
        nrow(combat_input), nrow(rescued_counts)))

stopifnot(identical(colnames(combat_input), names(batch_vec)))   # column<->batch alignment
combat_counts <- ComBat(dat = combat_input, batch = batch_fac, mod = mod,
                        par.prior = TRUE, prior.plots = FALSE)
combat_counts <- rbind(combat_counts, rescued_counts)

# =============================================================================
# WRITE combined matrix + per-experiment splits (UQ+log2+ComBat)
# =============================================================================
write_matrix_outputs(combat_counts, output_counts, output_dir, experiments, "UQ+log2+ComBat")
message("Done.")
