# Export full DESeq2 results for all 4 podocyte experiments
#
# Reads raw counts from raw_counts_split/, runs DESeq2, exports full tables
# (baseMean, log2FoldChange, lfcSE, stat, pvalue, padj, Binarized)
#
# Usage:
#   Rscript export_podocyte_deseq2_results.R

library(DESeq2)
library(readr)
library(dplyr)
library(tibble)

DATA_ROOT <- "/projects/mending/Raul/GlomerulusNetwork/data/podocyte_data"
OUT_DIR <- file.path(DATA_ROOT, "deseq2_results")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

PADJ_CUTOFF <- 0.05
LFC_CUTOFF <- 1.5

binarize_lfc <- function(df, padj_cutoff = PADJ_CUTOFF, lfc_cutoff = LFC_CUTOFF) {
    padj <- df[["padj"]]
    lfc  <- df[["log2FoldChange"]]
    out  <- rep(NA_real_, nrow(df))
    sig  <- !is.na(padj) & !is.na(lfc) & padj < padj_cutoff
    out[sig & lfc >  lfc_cutoff] <- 1
    out[sig & lfc < -lfc_cutoff] <- 0
    out
}

experiments <- list(
    VASN_KD = list(
        file = "NGS21-103_PARCC.csv",
        n_ctrl = 3
    ),
    LATS2_OE = list(
        file = "GSE114987_LATS2.csv",
        n_ctrl = 4
    ),
    RARRES1_OE = list(
        file = "GSE151484_RARRES1_OE.csv",
        n_ctrl = 3
    ),
    GPR124_OE = list(
        file = "GSE280773_GPR124.csv",
        n_ctrl = 3
    )
)

meta_rows <- c("annotation", "perturbed", "perturbation", "cell_line", "sigid")

for (exp_name in names(experiments)) {
    exp <- experiments[[exp_name]]
    cat(sprintf("\n══ %s ══\n", exp_name))

    # Load counts
    path <- file.path(DATA_ROOT, "raw_counts_split", exp$file)
    df <- read.csv(path, row.names = 1, check.names = FALSE)
    df <- df[!(rownames(df) %in% meta_rows), ]
    df <- apply(df, 2, as.numeric)
    df <- df[complete.cases(df) & rowSums(df) > 0, ]

    n_samples <- ncol(df)
    n_ctrl <- exp$n_ctrl

    metadata <- data.frame(
        condition = factor(
            c(rep("Control", n_ctrl), rep("Treated", n_samples - n_ctrl)),
            levels = c("Control", "Treated")
        ),
        row.names = colnames(df)
    )

    cat(sprintf("  %d genes x %d samples (%d ctrl + %d treated)\n",
                nrow(df), n_samples, n_ctrl, n_samples - n_ctrl))

    # DESeq2
    dds <- DESeqDataSetFromMatrix(countData = df, colData = metadata, design = ~condition)
    dds <- DESeq(dds)
    res <- results(dds)
    res <- res[order(res$padj), ]

    # Full results table
    res_df <- as.data.frame(res) %>%
        rownames_to_column("Gene")
    res_df$Binarized <- binarize_lfc(res_df)

    n_up <- sum(res_df$Binarized == 1, na.rm = TRUE)
    n_down <- sum(res_df$Binarized == 0, na.rm = TRUE)
    cat(sprintf("  DEGs: %d (↑%d ↓%d)\n", n_up + n_down, n_up, n_down))

    # Save full results
    out_path <- file.path(OUT_DIR, paste0(exp_name, "_DESeq2_full_results.csv"))
    write_csv(
        res_df %>% select(Gene, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj, Binarized),
        out_path
    )
    cat(sprintf("  Wrote: %s\n", out_path))

    # Save normalized counts
    norm_path <- file.path(OUT_DIR, paste0(exp_name, "_normalized_counts.csv"))
    norm <- counts(dds, normalized = TRUE) %>%
        as.data.frame() %>%
        rownames_to_column("Gene")
    write_csv(norm, norm_path)
    cat(sprintf("  Wrote: %s\n", norm_path))
}

cat("\nDone.\n")
