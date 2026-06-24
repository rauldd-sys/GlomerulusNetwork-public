# DESeq2 on HumanGlom FSGS: Living Donor controls vs FSGS patients
#
# Input: glomerulus_data/raw_counts_split/HumanGlom_FSGS.csv (NORDic format)
# Output: glomerulus_data/deseq2_results/HumanGlom_FSGS_DESeq2_full_results.csv
#
# Usage:
#   Rscript export_glom_human_fsgs_deseq2.R

.libPaths(c(file.path(Sys.getenv("HOME"), "R", "pec_lib"), .libPaths()))

library(DESeq2)
library(readr)
library(dplyr)
library(tibble)

DATA_ROOT <- "/projects/mending/Raul/GlomerulusNetwork/data/glomerulus_data"
OUT_DESEQ <- file.path(DATA_ROOT, "deseq2_results")
dir.create(OUT_DESEQ, recursive = TRUE, showWarnings = FALSE)

meta_rows <- c("annotation", "perturbed", "perturbation", "cell_line", "sigid")

cat("Loading HumanGlom_FSGS counts...\n")
df <- read.csv(file.path(DATA_ROOT, "raw_counts_split", "HumanGlom_FSGS.csv"),
               row.names = 1, check.names = FALSE)

meta <- df[rownames(df) %in% meta_rows, , drop = FALSE]
counts <- df[!(rownames(df) %in% meta_rows), , drop = FALSE]
counts <- apply(counts, 2, as.numeric)
rownames(counts) <- rownames(df)[!(rownames(df) %in% meta_rows)]

n_ctrl <- sum(grepl("CTRL", colnames(counts)))
condition <- ifelse(grepl("CTRL", colnames(counts)), "control", "FSGS")
col_data <- data.frame(condition = factor(condition, levels = c("control", "FSGS")),
                       row.names = colnames(counts))

cat(sprintf("  %d genes, %d controls, %d FSGS\n",
            nrow(counts), sum(condition == "control"), sum(condition == "FSGS")))

dds <- DESeqDataSetFromMatrix(countData = round(counts),
                              colData = col_data,
                              design = ~ condition)
dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", "FSGS", "control"))
res_df <- as.data.frame(res) %>%
    rownames_to_column("Gene") %>%
    arrange(padj)

out_path <- file.path(OUT_DESEQ, "HumanGlom_FSGS_DESeq2_full_results.csv")
write_csv(res_df, out_path)

sig <- sum(!is.na(res_df$padj) & res_df$padj < 0.05, na.rm = TRUE)
cat(sprintf("  %d total genes, %d DEGs at padj<0.05\n", nrow(res_df), sig))
cat(sprintf("  Written to %s\n", out_path))
