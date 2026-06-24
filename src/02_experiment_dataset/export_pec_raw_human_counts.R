#!/usr/bin/env Rscript
# export_pec_raw_human_counts.R
#
# Produce RAW (integer) human-ortholog count matrices for the two PEC
# experiments and assemble the union matrix that feeds ComBat-seq.
# exp_PEC_deseq.R only writes *normalized* human counts; ComBat-seq needs
# raw counts, so this script regenerates them via the shared recovery library.
#
# Outputs (under data/pec_data/):
#   raw_counts_split/NGS23-014_PEC_EGFR_OE.csv   (mouse, ~16,578 human genes x 6)
#   raw_counts_split/Rat_PEC_TGFB1_OE.csv        (rat,   ~2,038 human genes x 10)
#   raw_counts/combined_raw_counts_matrix.csv    (union, ~16,613 genes x 16; zero-filled)
#
# Usage:
#   Rscript export_pec_raw_human_counts.R [PROJECT_ROOT]
# Defaults PROJECT_ROOT to two levels above this script.

suppressPackageStartupMessages({
  library(tximport)
  library(readxl)
  library(dplyr)
  library(tibble)
  library(readr)
})

args <- commandArgs(trailingOnly = TRUE)
SCRIPT_DIR <- tryCatch(
  dirname(normalizePath(sub("^--file=", "",
    grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)))),
  error = function(e) getwd()
)
PROJECT_ROOT <- if (length(args) >= 1) args[1] else normalizePath(file.path(SCRIPT_DIR, "..", ".."))
DATA_ROOT <- file.path(PROJECT_ROOT, "data")
cat("PROJECT_ROOT:", PROJECT_ROOT, "\n")

# Use the personal lib that holds the ortholog annotation packages, if present.
pec_lib <- file.path(Sys.getenv("HOME"), "R", "pec_lib")
if (dir.exists(pec_lib)) .libPaths(c(pec_lib, .libPaths()))

source(file.path(SCRIPT_DIR, "norm_pipeline", "orthologs_to_human.R"))

# orthologs_to_human.R loads AnnotationDbi/S4Vectors, which mask these.
select <- dplyr::select
rename <- dplyr::rename

OUT_SPLIT <- file.path(DATA_ROOT, "pec_data", "raw_counts_split")
OUT_UNION <- file.path(DATA_ROOT, "pec_data", "raw_counts")
dir.create(OUT_SPLIT, showWarnings = FALSE, recursive = TRUE)
dir.create(OUT_UNION, showWarnings = FALSE, recursive = TRUE)

# ── MOUSE (HB-EGF OE) raw human counts ────────────────────────────────────────
cat("\n== Mouse PEC (EGFR/HB-EGF OE) ==\n")
mouse_excel <- read_xlsx(file.path(DATA_ROOT, "PARCC",
  "A_NGS23-014_Mouse_PEC_HB-EGF_vs_CT.xlsx"))
mouse_map <- mouse_excel %>% select(ensembl_gene_id, mgi_symbol)

rsem_dir <- file.path(DATA_ROOT, "PARCC", "raw",
  "Donnees_RSEM_brutes NGS23-014_Mouse_PEC")
rsem_files <- c(
  DMSO_1 = file.path(rsem_dir, "DMSO1_S1.resultsRSEM.genes.results"),
  DMSO_2 = file.path(rsem_dir, "DMSO2_S2.resultsRSEM.genes.results"),
  DMSO_3 = file.path(rsem_dir, "DMSO3_S3.resultsRSEM.genes.results"),
  EGFR_1 = file.path(rsem_dir, "HB-EGF1_S4.resultsRSEM.genes.results"),
  EGFR_2 = file.path(rsem_dir, "HB-EGF2_S5.resultsRSEM.genes.results"),
  EGFR_3 = file.path(rsem_dir, "HB-EGF3_S6.resultsRSEM.genes.results")
)
stopifnot(all(file.exists(rsem_files)))
txi <- tximport(rsem_files, type = "rsem", txIn = FALSE, txOut = FALSE)
keep <- apply(txi$length, 1, function(r) all(r > 0))
mouse_counts <- round(txi$counts[keep, ])
storage.mode(mouse_counts) <- "integer"
mouse_syms <- resolve_symbols(rownames(mouse_counts), mouse_map, "mgi_symbol",
  species_orgdb("mouse"))
mouse_human <- aggregate_counts_to_human(mouse_counts, mouse_syms, species_orgdb("mouse"))

# ── RAT (TGF-beta1 OE) raw human counts ───────────────────────────────────────
cat("\n== Rat PEC (TGFB1 OE) ==\n")
rat_excel <- read_xlsx(file.path(DATA_ROOT, "PARCC", "A_Rat_PEC_TGF_vs_CT_.xlsx"))
rat_map <- rat_excel %>% select(gene_id, gene_name) %>%
  rename(ensembl_gene_id = gene_id)
rat_count_cols <- c(
  "BL_48_1_count", "BL_48_3_count", "BL_48_4_count", "BL_48_5_count", "BL_48_6_count",
  "TGFb_48_1_count", "TGFb_48_3_count", "TGFb_48_4_count", "TGFb_48_5_count", "TGFb_48_6_count"
)
rat_counts <- rat_excel %>%
  select(gene_id, all_of(rat_count_cols)) %>%
  distinct(gene_id, .keep_all = TRUE) %>%
  column_to_rownames("gene_id") %>%
  as.matrix()
storage.mode(rat_counts) <- "integer"
rat_counts <- rat_counts[complete.cases(rat_counts) & rowSums(rat_counts) > 0, ]
rat_syms <- resolve_symbols(rownames(rat_counts), rat_map, "gene_name",
  species_orgdb("rat"))
rat_human <- aggregate_counts_to_human(rat_counts, rat_syms, species_orgdb("rat"))

# ── Write per-experiment raw human matrices ───────────────────────────────────
write_csv(as.data.frame(mouse_human) %>% rownames_to_column("Gene"),
  file.path(OUT_SPLIT, "NGS23-014_PEC_EGFR_OE.csv"))
write_csv(as.data.frame(rat_human) %>% rownames_to_column("Gene"),
  file.path(OUT_SPLIT, "Rat_PEC_TGFB1_OE.csv"))
cat("\nWrote per-experiment raw human matrices:",
  nrow(mouse_human), "mouse genes,", nrow(rat_human), "rat genes\n")

# ── Union matrix (outer join, experiment-private genes zero-filled) ───────────
all_genes <- union(rownames(mouse_human), rownames(rat_human))
union_mat <- matrix(0L, nrow = length(all_genes),
  ncol = ncol(mouse_human) + ncol(rat_human),
  dimnames = list(all_genes, c(colnames(mouse_human), colnames(rat_human))))
union_mat[rownames(mouse_human), colnames(mouse_human)] <- mouse_human
union_mat[rownames(rat_human), colnames(rat_human)] <- rat_human

write_csv(as.data.frame(union_mat) %>% rownames_to_column("Gene"),
  file.path(OUT_UNION, "combined_raw_counts_matrix.csv"))
cat("Wrote union matrix:", nrow(union_mat), "genes x", ncol(union_mat), "samples\n")
cat("  shared genes:", length(intersect(rownames(mouse_human), rownames(rat_human))), "\n")
cat("  EGFR present:", "EGFR" %in% all_genes, " TGFB1 present:", "TGFB1" %in% all_genes, "\n")
cat("Done.\n")
