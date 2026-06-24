#!/usr/bin/env Rscript
# raw_split.R
#
# Splits a combined integer count matrix into per-experiment NORDic-format CSVs
# WITHOUT any normalization. Designed to feed raw (or ComBat-seq corrected)
# integer counts into downstream tools that perform their own normalization
# (e.g. NORDic's binarize_experiments()).
#
# For size-factor normalized output use normalize_split.R instead.
#
# Input:  plain CSV — first column "Gene", remaining columns are samples
#         (integer counts, no metadata rows)
# Output: one per-experiment CSV with NORDic metadata rows:
#         annotation / perturbed / perturbation / cell_line / sigid
#
# Usage (interactive):  source("raw_split.R")
# Usage (CLI):          Rscript raw_split.R

suppressPackageStartupMessages({
  library(jsonlite)
  library(readr)
  library(dplyr)
  library(tibble)
})

# =============================================================================
# CONFIG — JSON-driven
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
cfg_path <- if (length(args) >= 1) args[1] else "experiments_config.json"
section  <- if (length(args) >= 2) args[2] else "split"
if (!file.exists(cfg_path)) stop("Config not found: ", cfg_path)

cfg <- fromJSON(cfg_path, simplifyVector = FALSE)
split_cfg <- cfg[[section]]
if (is.null(split_cfg)) stop("Config section not found: ", section)

INPUT_COUNTS <- split_cfg$input_counts
OUTPUT_DIR   <- split_cfg$output_dir
EXPERIMENTS  <- split_cfg$experiments

# =============================================================================
# LOAD
# =============================================================================

message("Reading: ", INPUT_COUNTS)
counts_mat <- read_csv(INPUT_COUNTS, show_col_types = FALSE) %>%
  column_to_rownames("Gene") %>%
  as.matrix()
storage.mode(counts_mat) <- "integer"
message(sprintf("Matrix: %d genes x %d samples", nrow(counts_mat), ncol(counts_mat)))

all_samps <- unlist(lapply(EXPERIMENTS, function(e) {
  c(unlist(e$ctrl, use.names = FALSE), unlist(e$treat, use.names = FALSE))
}), use.names = FALSE)
missing   <- setdiff(all_samps, colnames(counts_mat))
if (length(missing) > 0)
  stop("Samples not found in matrix: ", paste(missing, collapse = ", "))

# =============================================================================
# SPLIT AND WRITE
# =============================================================================

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

for (exp in EXPERIMENTS) {
  ctrl    <- unlist(exp$ctrl, use.names = FALSE)
  treat   <- unlist(exp$treat, use.names = FALSE)
  samples <- c(ctrl, treat)
  n_ctrl  <- length(ctrl)
  n_treat <- length(treat)

  meta_block <- rbind(
    annotation   = c(rep("1",             n_ctrl), rep("2",               n_treat)),
    perturbed    = c(rep("None",          n_ctrl), rep(exp$perturbed,     n_treat)),
    perturbation = c(rep("None",          n_ctrl), rep(exp$perturbation,  n_treat)),
    cell_line    = rep(exp$cell_line,     n_ctrl + n_treat),
    sigid        = samples
  )
  colnames(meta_block) <- samples

  meta_df   <- as.data.frame(meta_block, stringsAsFactors = FALSE) %>%
    rownames_to_column("Gene")
  counts_df <- as.data.frame(counts_mat[, samples, drop = FALSE]) %>%
    rownames_to_column("Gene") %>%
    mutate(across(-Gene, as.character))

  bind_rows(meta_df, counts_df) %>%
    write_csv(file.path(OUTPUT_DIR, exp$fname))

  message(sprintf("Written: %-35s  %d genes,  %d ctrl + %d treated",
    exp$fname, nrow(counts_df), n_ctrl, n_treat))
}

message("Done.")
