#!/usr/bin/env Rscript
# combatseq.R
#
# Run ComBat-seq on a merged raw count matrix, preserving genes that are
# batch-specific (or forced) by re-attaching their uncorrected counts.
#
# Usage:
#   Rscript combatseq.R experiments_config.json

suppressPackageStartupMessages({
  library(jsonlite)
  library(readr)
  library(dplyr)
  library(tibble)
  library(sva)
})

args <- commandArgs(trailingOnly = TRUE)
cfg_path <- if (length(args) >= 1) args[1] else "experiments_config.json"
if (!file.exists(cfg_path)) stop("Config not found: ", cfg_path)

cfg <- fromJSON(cfg_path, simplifyVector = FALSE)
combat_cfg <- cfg$combatseq
if (is.null(combat_cfg)) stop("Config missing combatseq section")

experiments <- combat_cfg$experiments
if (is.null(experiments)) experiments <- cfg$normalize$experiments
if (is.null(experiments)) stop("No experiments found for ComBat-seq")

input_counts <- combat_cfg$input_counts
output_counts <- combat_cfg$output_counts
force_keep <- unlist(combat_cfg$force_keep_genes, use.names = FALSE)

message("Reading: ", input_counts)
counts_mat <- read_csv(input_counts, show_col_types = FALSE) %>%
  column_to_rownames("Gene") %>%
  as.matrix()
storage.mode(counts_mat) <- "integer"

all_ctrl <- unlist(lapply(experiments, function(e) unlist(e$ctrl, use.names = FALSE)), use.names = FALSE)
all_treat <- unlist(lapply(experiments, function(e) unlist(e$treat, use.names = FALSE)), use.names = FALSE)
all_samps <- c(all_ctrl, all_treat)

missing_samps <- setdiff(all_samps, colnames(counts_mat))
if (length(missing_samps) > 0) {
  stop("Samples in EXPERIMENTS not found in matrix: ", paste(missing_samps, collapse = ", "))
}

counts_ordered <- counts_mat[, all_samps, drop = FALSE]

# Build batch vector by experiment id
batch_vec <- rep(NA_integer_, length(all_samps))
names(batch_vec) <- all_samps
for (i in seq_along(experiments)) {
  exp <- experiments[[i]]
  exp_samples <- c(
    unlist(exp$ctrl, use.names = FALSE),
    unlist(exp$treat, use.names = FALSE)
  )
  batch_vec[exp_samples] <- i
}
if (any(is.na(batch_vec))) stop("Batch assignment incomplete")

# Group = Control vs Experiment
group_vec <- ifelse(all_samps %in% all_ctrl, "Control", "Experiment")

# ComBat-seq requires genes nonzero in every batch
keep_by_batch <- lapply(seq_along(experiments), function(i) {
  cols <- names(batch_vec)[batch_vec == i]
  apply(counts_ordered[, cols, drop = FALSE], 1, function(x) !all(x == 0))
})
keep_all <- Reduce(`&`, keep_by_batch)
keep_any <- Reduce(`|`, keep_by_batch)

is_forced <- rownames(counts_ordered) %in% force_keep
save_mask <- (!keep_all) & (keep_any | is_forced)

rescued_counts <- counts_ordered[save_mask, , drop = FALSE]
combat_input <- counts_ordered[keep_all, , drop = FALSE]

message(sprintf(
  "ComBat-seq input: %d genes. Rescued (single-batch / forced): %d",
  nrow(combat_input), nrow(rescued_counts)
))

combat_counts <- ComBat_seq(
  counts = combat_input,
  batch  = batch_vec,
  group  = group_vec,
  shrink = TRUE,
  shrink.disp = TRUE,
  gene.subset.n = 500
)

combat_counts <- rbind(combat_counts, rescued_counts)

out_dir <- dirname(output_counts)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

as.data.frame(combat_counts) %>%
  rownames_to_column("Gene") %>%
  write_csv(output_counts)

message("ComBat-seq output written: ", output_counts)
