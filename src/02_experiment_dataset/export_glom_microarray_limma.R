# limma on glomerulus microarray datasets: LD controls vs FSGS
#
# Input: glomerulus_data/raw_counts_split/GSE104948_GPL22945_FSGS.csv
#        glomerulus_data/raw_counts_split/GSE104948_GPL24120_FSGS.csv
#        glomerulus_data/raw_counts_split/GSE104066_NEPTUNE_FSGS.csv
#
# These are pre-processed expression matrices (not raw counts), so we use
# limma instead of DESeq2. Values are log2-scale intensities.
#
# Output: glomerulus_data/deseq2_results/{name}_limma_full_results.csv
#         (same columns as DESeq2: Gene, log2FoldChange, padj, etc.)
#
# Usage:
#   Rscript export_glom_microarray_limma.R

.libPaths(c(file.path(Sys.getenv("HOME"), "R", "pec_lib"), .libPaths()))

library(limma)
library(readr)
library(dplyr)
library(tibble)

DATA_ROOT <- "/projects/mending/Raul/GlomerulusNetwork/data/glomerulus_data"
OUT_DIR <- file.path(DATA_ROOT, "deseq2_results")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

meta_rows <- c("annotation", "perturbed", "perturbation", "cell_line", "sigid")

run_limma <- function(csv_file, name, ctrl_pattern, disease_pattern) {
    cat(sprintf("\n══ %s ══\n", name))

    df <- read.csv(file.path(DATA_ROOT, "raw_counts_split", csv_file),
                   row.names = 1, check.names = FALSE)
    meta <- df[rownames(df) %in% meta_rows, , drop = FALSE]
    expr <- df[!(rownames(df) %in% meta_rows), , drop = FALSE]
    expr <- apply(expr, 2, as.numeric)
    rownames(expr) <- rownames(df)[!(rownames(df) %in% meta_rows)]

    is_ctrl <- grepl(ctrl_pattern, colnames(expr))
    is_disease <- grepl(disease_pattern, colnames(expr))
    condition <- rep(NA, ncol(expr))
    condition[is_ctrl] <- "control"
    condition[is_disease] <- "FSGS"
    keep <- !is.na(condition)
    expr <- expr[, keep]
    condition <- factor(condition[keep], levels = c("control", "FSGS"))

    cat(sprintf("  %d genes, %d controls, %d FSGS\n",
                nrow(expr), sum(condition == "control"), sum(condition == "FSGS")))

    design <- model.matrix(~ condition)
    fit <- lmFit(expr, design)
    fit <- eBayes(fit)
    res <- topTable(fit, coef = "conditionFSGS", number = Inf, sort.by = "none")

    res_df <- res %>%
        rownames_to_column("Gene") %>%
        rename(log2FoldChange = logFC, padj = adj.P.Val) %>%
        select(Gene, log2FoldChange, AveExpr, t, P.Value, padj) %>%
        arrange(padj)

    out_path <- file.path(OUT_DIR, paste0(name, "_limma_full_results.csv"))
    write_csv(res_df, out_path)

    sig <- sum(!is.na(res_df$padj) & res_df$padj < 0.05, na.rm = TRUE)
    cat(sprintf("  %d DEGs at padj<0.05\n", sig))
    cat(sprintf("  Written to %s\n", out_path))
}

run_limma("GSE104948_GPL22945_FSGS.csv",
          "GSE104948_GPL22945_FSGS",
          ctrl_pattern = "LD",
          disease_pattern = "FSGS")

run_limma("GSE104948_GPL24120_FSGS.csv",
          "GSE104948_GPL24120_FSGS",
          ctrl_pattern = "LD",
          disease_pattern = "FSGS")

run_limma("GSE104066_NEPTUNE_FSGS.csv",
          "GSE104066_NEPTUNE_FSGS",
          ctrl_pattern = "LD",
          disease_pattern = "FSGS")
