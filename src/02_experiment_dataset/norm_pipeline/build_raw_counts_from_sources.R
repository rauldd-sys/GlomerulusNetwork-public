#!/usr/bin/env Rscript
# build_raw_counts_from_sources.R
#
# Build a merged raw-counts matrix (Gene x Sample) from source datasets,
# using a JSON config for sample lists and file locations. Avoids PEPR.
#
# Usage:
#   Rscript build_raw_counts_from_sources.R experiments_config.json

suppressPackageStartupMessages({
  library(jsonlite)
  library(tximport)
  library(readr)
  library(dplyr)
  library(tibble)
})

args <- commandArgs(trailingOnly = TRUE)
cfg_path <- if (length(args) >= 1) args[1] else "experiments_config.json"
if (!file.exists(cfg_path)) stop("Config not found: ", cfg_path)

cfg <- fromJSON(cfg_path, simplifyVector = FALSE)
if (is.null(cfg$raw_sources) || is.null(cfg$paths$raw_counts_out)) {
  stop("Config missing raw_sources or paths.raw_counts_out")
}

read_annotation <- function(ann_cfg) {
  ann <- read_tsv(ann_cfg$path, show_col_types = FALSE)
  list(
    df = ann,
    id_col = ann_cfg$id_col,
    symbol_col = ann_cfg$symbol_col
  )
}

apply_hgnc <- function(df, ann) {
  ids <- rownames(df)
  id_col <- ann$id_col
  symbol_col <- ann$symbol_col
  symbols <- ann$df[[symbol_col]][match(as.character(ids), ann$df[[id_col]])]
  symbols[is.na(symbols) | symbols == ""] <- ids[is.na(symbols) | symbols == ""]
  df$Gene <- make.unique(symbols)
  df %>% relocate(Gene)
}

read_rsem_counts <- function(src) {
  rsem_files <- unlist(src$rsem_files, use.names = FALSE)
  if (is.null(names(src$rsem_files)) || any(names(src$rsem_files) == "")) {
    stop("rsem_files must be a named object in the JSON config")
  }
  names(rsem_files) <- names(src$rsem_files)
  rsem_files <- file.path(src$rsem_dir, rsem_files)

  txi <- tximport(rsem_files, type = "rsem", txIn = FALSE, txOut = FALSE)
  keep <- apply(txi$length, 1, function(row) all(row > 0))
  counts <- round(txi$counts[keep, , drop = FALSE])
  colnames(counts) <- names(src$rsem_files)
  storage.mode(counts) <- "integer"
  as.data.frame(counts)
}

read_geo_counts <- function(src) {
  read_tsv(src$counts_path, show_col_types = FALSE) %>%
    column_to_rownames(src$id_col) %>%
    as.matrix() %>%
    round() %>%
    as.data.frame()
}

read_featurecounts <- function(src) {
  fc_raw <- read_tsv(src$counts_path, comment = "#", show_col_types = FALSE)
  counts <- fc_raw %>%
    select(-Chr, -Start, -End, -Strand, -Length) %>%
    rename_with(
      ~ sub(".*/hisat2/(.*)\\.markdup\\.sorted\\.bam", "\\1", .x),
      .cols = -Geneid
    ) %>%
    column_to_rownames("Geneid") %>%
    as.matrix()

  counts <- round(counts)
  storage.mode(counts) <- "integer"
  as.data.frame(counts)
}

# Build merged table
merged_list <- list()

for (src_name in names(cfg$raw_sources)) {
  src <- cfg$raw_sources[[src_name]]
  ann <- read_annotation(src$annotation_map)

  df <- switch(
    src$type,
    rsem = read_rsem_counts(src),
    geo_tsv = read_geo_counts(src),
    featurecounts = read_featurecounts(src),
    stop("Unknown source type: ", src$type)
  )

  df <- apply_hgnc(df, ann)
  merged_list[[src_name]] <- df
}

merged_counts <- Reduce(function(x, y) full_join(x, y, by = "Gene"), merged_list)
merged_counts <- merged_counts %>%
  mutate(across(-Gene, ~ ifelse(is.na(.), 0L, .)))

merged_mat <- merged_counts %>%
  column_to_rownames("Gene") %>%
  as.matrix()
storage.mode(merged_mat) <- "integer"

out_path <- cfg$paths$raw_counts_out
out_dir <- dirname(out_path)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

as.data.frame(merged_mat) %>%
  rownames_to_column("Gene") %>%
  write_csv(out_path)

message("Raw counts matrix written: ", out_path)
