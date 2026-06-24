#!/usr/bin/env Rscript
# normalize_split.R
#
# DESeq2 size-factor normalization of any integer count matrix, followed by
# per-experiment NORDic-format CSV output (one file per experiment).
#
# Designed to run on ComBat-seq output from experiments_deseq.R, but accepts
# any gene × sample integer count matrix — raw counts, RSEM expected counts, etc.
#
# Inputs
#   INPUT_COUNTS  — plain CSV: first column "Gene", remaining columns are samples
#   EXPERIMENTS   — list defining ctrl/treat samples and NORDic metadata per experiment
#
# Output
#   One CSV per experiment in OUTPUT_DIR, with NORDic metadata rows:
#   annotation / perturbed / perturbation / cell_line / sigid
#
# Usage (interactive):  source("normalize_split.R")
# Usage (CLI):          Rscript normalize_split.R

suppressPackageStartupMessages({
  library(DESeq2)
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
section  <- if (length(args) >= 2) args[2] else "normalize"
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
counts_df <- read_csv(INPUT_COUNTS, show_col_types = FALSE)
counts_df <- counts_df %>%
  mutate(across(-Gene, ~ suppressWarnings(as.numeric(.)))) %>%
  mutate(across(-Gene, ~ ifelse(is.finite(.), ., 0)))

counts_mat <- counts_df %>%
  column_to_rownames("Gene") %>%
  as.matrix()

counts_mat <- round(counts_mat)
int_max <- .Machine$integer.max
over_max <- counts_mat > int_max
if (any(over_max, na.rm = TRUE)) {
  n_over <- sum(over_max, na.rm = TRUE)
  message("Capping ", n_over, " values above integer max (", int_max, ")")
  counts_mat[over_max] <- int_max
}
storage.mode(counts_mat) <- "integer"

if (anyNA(counts_mat)) {
  na_mask <- apply(counts_mat, 1, function(x) any(is.na(x)))
  na_genes <- rownames(counts_mat)[na_mask]
  stop("NA values remain after cleaning in ", length(na_genes),
       " genes: ", paste(head(na_genes, 5), collapse = ", "))
}
message(sprintf("Matrix: %d genes x %d samples", nrow(counts_mat), ncol(counts_mat)))

# =============================================================================
# SIZE-FACTOR NORMALIZATION
# =============================================================================

all_ctrl  <- unlist(lapply(EXPERIMENTS, function(e) unlist(e$ctrl, use.names = FALSE)), use.names = FALSE)
all_treat <- unlist(lapply(EXPERIMENTS, function(e) unlist(e$treat, use.names = FALSE)), use.names = FALSE)
all_samps <- c(all_ctrl, all_treat)

missing_samps <- setdiff(all_samps, colnames(counts_mat))
if (length(missing_samps) > 0) {
  stop("Samples in EXPERIMENTS not found in matrix: ",
       paste(missing_samps, collapse = ", "))
}

sample_meta <- data.frame(
  condition = factor(
    ifelse(all_samps %in% all_ctrl, "Control", "Experiment"),
    levels = c("Control", "Experiment")
  ),
  row.names = all_samps
)

dds <- DESeqDataSetFromMatrix(
  countData = counts_mat[, all_samps, drop = FALSE],
  colData   = sample_meta,
  design    = ~ condition
)
dds      <- estimateSizeFactors(dds)
norm_mat <- counts(dds, normalized = TRUE)

message(sprintf("Size factors estimated (%d samples): %s",
  length(sizeFactors(dds)),
  paste(names(sizeFactors(dds)), round(sizeFactors(dds), 3), sep = "=", collapse = ", ")))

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
    annotation   = c(rep("1",              n_ctrl), rep("2",               n_treat)),
    perturbed    = c(rep("None",           n_ctrl), rep(exp$perturbed,     n_treat)),
    perturbation = c(rep("None",           n_ctrl), rep(exp$perturbation,  n_treat)),
    cell_line    = rep(exp$cell_line,      n_ctrl + n_treat),
    sigid        = samples
  )
  colnames(meta_block) <- samples

  meta_df   <- as.data.frame(meta_block, stringsAsFactors = FALSE) %>%
    rownames_to_column("Gene")
  counts_df <- as.data.frame(norm_mat[, samples, drop = FALSE]) %>%
    rownames_to_column("Gene") %>%
    mutate(across(-Gene, as.character))

  bind_rows(meta_df, counts_df) %>%
    write_csv(file.path(OUTPUT_DIR, exp$fname))

  message(sprintf("Written: %-35s  %d genes,  %d ctrl + %d treated",
    exp$fname, nrow(counts_df), n_ctrl, n_treat))
}

message("Done.")
