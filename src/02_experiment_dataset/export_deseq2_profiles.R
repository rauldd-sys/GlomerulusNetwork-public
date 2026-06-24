# Export DESeq2 control-state profiles for Boolean network binarization
#
# For each experiment, exports a per-gene profile CSV containing:
#   Gene           — gene symbol (rowname from raw counts)
#   ctrl_mean_norm — mean DESeq2-normalized count across control samples
#   dispersion     — gene-wise shrunken dispersion (alpha)
#   vst_ctrl_mean  — mean VST-transformed value across control samples
#   if_threshold   — DESeq2 independent filtering baseMean threshold
#   baseMean       — baseMean from DESeq2 results (mean across ALL samples)
#   log2FoldChange — from DESeq2 results
#   padj           — from DESeq2 results
#
# Usage:
#   Rscript export_deseq2_profiles.R <cell_type>
#   cell_type: "podocyte", "pec", or "glomerulus"
#
# Outputs go to: data/<cell_type>_data/deseq2_results/<exp>_profile.csv

.libPaths(c(file.path(Sys.getenv("HOME"), "R", "pec_lib"), .libPaths()))

library(DESeq2)
library(readr)
library(dplyr)
library(tibble)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
    stop("Usage: Rscript export_deseq2_profiles.R <podocyte|pec|glomerulus>")
}
cell_type <- args[1]

DATA_ROOT <- "/projects/mending/Raul/GlomerulusNetwork/data"
meta_rows <- c("annotation", "perturbed", "perturbation", "cell_line", "sigid")

# ── Experiment definitions ───────────────────────────────────────────────────

if (cell_type == "podocyte") {
    data_dir <- file.path(DATA_ROOT, "podocyte_data")
    experiments <- list(
        VASN_KD     = list(file = "NGS21-103_PARCC.csv",          n_ctrl = 3),
        LATS2_OE    = list(file = "GSE114987_LATS2.csv",          n_ctrl = 4),
        RARRES1_OE  = list(file = "GSE151484_RARRES1_OE.csv",     n_ctrl = 3),
        GPR124_OE   = list(file = "GSE280773_GPR124.csv",         n_ctrl = 3)
    )
} else if (cell_type == "pec") {
    data_dir <- file.path(DATA_ROOT, "pec_data")
    experiments <- list(
        PEC_EGFR_OE  = list(file = "NGS23-014_PEC_EGFR_OE.csv",  n_ctrl = 3),
        PEC_TGFB1_OE = list(file = "Rat_PEC_TGFB1_OE.csv",       n_ctrl = 5)
    )
} else if (cell_type == "glomerulus") {
    data_dir <- file.path(DATA_ROOT, "glomerulus_data")
    experiments <- list(
        HumanGlom_FSGS    = list(file = "HumanGlom_FSGS.csv",    n_ctrl = 8),
        MouseGlom_VASN_KO = list(file = "MouseGlom_VASN_KO.csv", n_ctrl = 5)
    )
} else {
    stop("Unknown cell_type: ", cell_type)
}

out_dir <- file.path(data_dir, "deseq2_results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── Process each experiment ──────────────────────────────────────────────────

for (exp_name in names(experiments)) {
    exp <- experiments[[exp_name]]
    cat(sprintf("\n══════════ %s ══════════\n", exp_name))

    # 1. Load raw counts (gene symbols are rownames)
    path <- file.path(data_dir, "raw_counts_split", exp$file)
    df <- read.csv(path, row.names = 1, check.names = FALSE)
    df <- df[!(rownames(df) %in% meta_rows), , drop = FALSE]
    counts <- apply(df, 2, as.numeric)
    rownames(counts) <- rownames(df)

    # Drop rows with NA gene names or all-zero
    keep <- !is.na(rownames(counts)) & rownames(counts) != "" & rowSums(counts, na.rm = TRUE) > 0
    counts <- counts[keep, , drop = FALSE]

    n_ctrl <- exp$n_ctrl
    n_total <- ncol(counts)
    condition <- factor(
        c(rep("control", n_ctrl), rep("treated", n_total - n_ctrl)),
        levels = c("control", "treated")
    )
    col_data <- data.frame(condition = condition, row.names = colnames(counts))

    cat(sprintf("  %d genes, %d controls, %d treated\n",
                nrow(counts), n_ctrl, n_total - n_ctrl))

    # 2. Run DESeq2
    dds <- DESeqDataSetFromMatrix(
        countData = round(counts),
        colData   = col_data,
        design    = ~ condition
    )
    dds <- DESeq(dds)

    # 3. Extract DESeq2 results + independent filtering threshold
    res <- results(dds, contrast = c("condition", "treated", "control"))
    if_threshold <- metadata(res)$filterThreshold
    cat(sprintf("  Independent filtering threshold (baseMean): %.2f\n", if_threshold))

    res_df <- as.data.frame(res) %>%
        rownames_to_column("Gene") %>%
        arrange(padj)

    # 4. Normalized counts (size-factor corrected) — control samples only
    norm_counts <- counts(dds, normalized = TRUE)
    ctrl_cols <- colnames(norm_counts)[1:n_ctrl]
    ctrl_mean_norm <- rowMeans(norm_counts[, ctrl_cols, drop = FALSE])

    # 5. Gene-wise dispersion (after shrinkage)
    dispersions <- mcols(dds)$dispersion
    names(dispersions) <- rownames(dds)

    # 6. rlog transformation — control samples only
    #    rlog is preferred over VST for small sample sizes (n < 30)
    rlog_obj <- rlog(dds, blind = FALSE)
    rlog_mat <- assay(rlog_obj)
    rlog_ctrl_mean <- rowMeans(rlog_mat[, ctrl_cols, drop = FALSE])

    # 7. Assemble profile
    profile <- data.frame(
        Gene           = rownames(dds),
        ctrl_mean_norm = ctrl_mean_norm,
        dispersion     = dispersions,
        rlog_ctrl_mean = rlog_ctrl_mean,
        if_threshold   = if_threshold,
        baseMean       = res_df$baseMean[match(rownames(dds), res_df$Gene)],
        log2FoldChange = res_df$log2FoldChange[match(rownames(dds), res_df$Gene)],
        padj           = res_df$padj[match(rownames(dds), res_df$Gene)],
        stringsAsFactors = FALSE
    )

    # Write profile
    profile_path <- file.path(out_dir, paste0(exp_name, "_profile.csv"))
    write_csv(profile, profile_path)

    # Write full DESeq2 results (with gene symbols, replaces old Entrez-keyed files)
    results_path <- file.path(out_dir, paste0(exp_name, "_DESeq2_symbols.csv"))
    write_csv(res_df, results_path)

    # Summary
    sig_005 <- sum(!is.na(profile$padj) & profile$padj < 0.005 &
                   !is.na(profile$log2FoldChange) & abs(profile$log2FoldChange) >= 1.5,
                   na.rm = TRUE)
    cat(sprintf("  DEGs (padj<0.005, |lfc|>=1.5): %d\n", sig_005))
    cat(sprintf("  rlog range: [%.2f, %.2f], median=%.2f\n",
                min(rlog_ctrl_mean), max(rlog_ctrl_mean), median(rlog_ctrl_mean)))
    cat(sprintf("  Dispersion median: %.4f (CV=%.0f%%)\n",
                median(dispersions, na.rm = TRUE),
                100 * sqrt(median(dispersions, na.rm = TRUE))))
    cat(sprintf("  → %s\n", profile_path))
    cat(sprintf("  → %s\n", results_path))
}

cat("\nDone.\n")
