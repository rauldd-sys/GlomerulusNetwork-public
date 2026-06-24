# Process mouse glomerulus VASN KO: RSEM → tximport → ortholog mapping → NORDic format
#
# Reuses the same ortholog pipeline as PEC mouse (exp_PEC_deseq.R).
#
# Input: RSEM .genes.results files from NGS21-103 Glom souris VASN
# Output:
#   - glomerulus_data/raw_counts_split/MouseGlom_VASN_KO.csv (NORDic format, human orthologs)
#   - glomerulus_data/deseq2_results/MouseGlom_VASN_KO_DESeq2_full_results.csv
#
# Usage:
#   Rscript process_glomerulus_mouse_vasn.R

.libPaths(c(file.path(Sys.getenv("HOME"), "R", "pec_lib"), .libPaths()))

library(DESeq2)
library(tximport)
library(AnnotationDbi)
library(org.Mm.eg.db)
library(org.Hs.eg.db)
library(Orthology.eg.db)
library(readr)
library(dplyr)
library(tibble)

DATA_ROOT <- "/projects/mending/Raul/GlomerulusNetwork/data"
GLOM_DIR <- file.path(DATA_ROOT, "glomerulus_data")
OUT_SPLIT <- file.path(GLOM_DIR, "raw_counts_split")
OUT_DESEQ <- file.path(GLOM_DIR, "deseq2_results")
dir.create(OUT_SPLIT, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_DESEQ, recursive = TRUE, showWarnings = FALSE)

PADJ_CUTOFF <- 0.05
LFC_CUTOFF <- 1.5

# ── Load RSEM via tximport ────────────────────────────────────────────────────
cat("Loading RSEM files...\n")
rsem_dir <- file.path(DATA_ROOT, "PARCC", "raw", "Donnees RSEM brutes NGS21-103 Glom souris VASN")

rsem_files <- c(
    `331_WT`  = file.path(rsem_dir, "331_WT_S1.resultsRSEM.genes.results"),
    `358_WT`  = file.path(rsem_dir, "358_WT_S2.resultsRSEM.genes.results"),
    `362_WT`  = file.path(rsem_dir, "362_WT_S3.resultsRSEM.genes.results"),
    `395_WT`  = file.path(rsem_dir, "395_WT_S4.resultsRSEM.genes.results"),
    `401_WT`  = file.path(rsem_dir, "401_WT_S5.resultsRSEM.genes.results"),
    `254_KO`  = file.path(rsem_dir, "254_KO_S6.resultsRSEM.genes.results"),
    `382_KO`  = file.path(rsem_dir, "382_KO_S7.resultsRSEM.genes.results"),
    `383_KO`  = file.path(rsem_dir, "383_KO_S8.resultsRSEM.genes.results"),
    `390_KO`  = file.path(rsem_dir, "390_KO_S9.resultsRSEM.genes.results"),
    `403_KO`  = file.path(rsem_dir, "403_KO_S10.resultsRSEM.genes.results")
)

txi <- tximport(rsem_files, type = "rsem", txIn = FALSE, txOut = FALSE)

# Remove genes with zero effective length
keep <- apply(txi$length, 1, function(row) all(row > 0))
txi$abundance <- txi$abundance[keep, ]
txi$counts <- txi$counts[keep, ]
txi$length <- txi$length[keep, ]

counts_native <- round(txi$counts)
storage.mode(counts_native) <- "integer"
cat(sprintf("  %d mouse genes x %d samples\n", nrow(counts_native), ncol(counts_native)))

# ── Ortholog mapping (mouse → human) ─────────────────────────────────────────
cat("\nMapping mouse → human orthologs...\n")

# Get mouse gene symbols from Ensembl IDs
mouse_symbols <- suppressMessages(AnnotationDbi::mapIds(
    org.Mm.eg.db,
    keys = rownames(counts_native),
    column = "SYMBOL",
    keytype = "ENSEMBL",
    multiVals = "first"
))

# Mouse symbol → mouse Entrez
unique_syms <- unique(mouse_symbols[!is.na(mouse_symbols)])
src_entrez <- suppressMessages(AnnotationDbi::mapIds(
    org.Mm.eg.db,
    keys = unique_syms,
    column = "ENTREZID",
    keytype = "SYMBOL",
    multiVals = "first"
))

# Fallback: ALIAS for unmapped
unmapped <- names(src_entrez)[is.na(src_entrez)]
if (length(unmapped) > 0) {
    alias_entrez <- tryCatch(
        suppressMessages(AnnotationDbi::mapIds(
            org.Mm.eg.db, keys = unmapped, column = "ENTREZID",
            keytype = "ALIAS", multiVals = "first"
        )),
        error = function(e) setNames(rep(NA_character_, length(unmapped)), unmapped)
    )
    recovered <- sum(!is.na(alias_entrez))
    cat(sprintf("  ALIAS fallback recovered %d symbols\n", recovered))
    src_entrez[names(alias_entrez)] <- alias_entrez
}

src_entrez_vec <- unname(src_entrez[mouse_symbols])

# Mouse Entrez → Human Entrez
valid_entrez <- as.character(unique(src_entrez_vec[!is.na(src_entrez_vec)]))
human_entrez_map <- suppressMessages(AnnotationDbi::mapIds(
    Orthology.eg.db, keys = valid_entrez,
    column = "Homo.sapiens", keytype = "Mus.musculus", multiVals = "first"
))
human_entrez_vec <- as.character(unname(human_entrez_map[src_entrez_vec]))

# Human Entrez → HGNC symbol
valid_human <- unique(human_entrez_vec[!is.na(human_entrez_vec)])
human_sym_map <- suppressMessages(AnnotationDbi::mapIds(
    org.Hs.eg.db, keys = valid_human,
    column = "SYMBOL", keytype = "ENTREZID", multiVals = "first"
))
human_symbols <- unname(human_sym_map[human_entrez_vec])

mapped <- sum(!is.na(human_symbols))
cat(sprintf("  Mapped: %d / %d mouse genes → %d unique human genes\n",
            mapped, nrow(counts_native), length(unique(human_symbols[!is.na(human_symbols)]))))

# Aggregate by sum
keep_mapped <- !is.na(human_symbols)
agg <- rowsum(counts_native[keep_mapped, , drop = FALSE], group = human_symbols[keep_mapped])
storage.mode(agg) <- "integer"
cat(sprintf("  Aggregated: %d human genes\n", nrow(agg)))

# ── Save raw human-ortholog counts ────────────────────────────────────────────
write_csv(
    as.data.frame(agg) %>% rownames_to_column("Gene"),
    file.path(GLOM_DIR, "raw", "MouseGlom_VASN_KO_raw_human_counts.csv")
)

# ── DESeq2 ────────────────────────────────────────────────────────────────────
cat("\nRunning DESeq2...\n")

ctrl_cols <- grep("_WT$", colnames(agg), value = TRUE)
ko_cols <- grep("_KO$", colnames(agg), value = TRUE)

metadata <- data.frame(
    condition = factor(
        c(rep("Control", length(ctrl_cols)), rep("VASN_KO", length(ko_cols))),
        levels = c("Control", "VASN_KO")
    ),
    row.names = c(ctrl_cols, ko_cols)
)

dds <- DESeqDataSetFromMatrix(
    countData = agg[, c(ctrl_cols, ko_cols)],
    colData = metadata, design = ~condition
)
dds <- DESeq(dds)
res <- results(dds)

res_df <- as.data.frame(res) %>%
    rownames_to_column("Gene") %>%
    mutate(Binarized = case_when(
        padj < PADJ_CUTOFF & log2FoldChange > LFC_CUTOFF ~ 1,
        padj < PADJ_CUTOFF & log2FoldChange < -LFC_CUTOFF ~ 0,
        TRUE ~ NA_real_
    ))

n_up <- sum(res_df$Binarized == 1, na.rm = TRUE)
n_down <- sum(res_df$Binarized == 0, na.rm = TRUE)
cat(sprintf("  DEGs: %d (up %d, down %d)\n", n_up + n_down, n_up, n_down))

# Save full DESeq2 results
write_csv(
    res_df %>% select(Gene, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj, Binarized),
    file.path(OUT_DESEQ, "MouseGlom_VASN_KO_DESeq2_full_results.csv")
)
cat("  Saved DESeq2 full results\n")

# ── NORDic format ─────────────────────────────────────────────────────────────
cat("\nCreating NORDic format...\n")

all_cols <- c(ctrl_cols, ko_cols)
meta_rows <- data.frame(matrix(NA, nrow = 5, ncol = length(all_cols)))
colnames(meta_rows) <- all_cols
rownames(meta_rows) <- c("annotation", "perturbed", "perturbation", "cell_line", "sigid")
for (col in ctrl_cols) {
    meta_rows["annotation", col] <- "1"
    meta_rows["perturbed", col] <- "None"
    meta_rows["perturbation", col] <- "None"
    meta_rows["cell_line", col] <- "GlomMouse"
    meta_rows["sigid", col] <- col
}
for (col in ko_cols) {
    meta_rows["annotation", col] <- "2"
    meta_rows["perturbed", col] <- "VASN"
    meta_rows["perturbation", col] <- "KD"
    meta_rows["cell_line", col] <- "GlomMouse"
    meta_rows["sigid", col] <- col
}

nordic_counts <- rbind(meta_rows, agg[, all_cols])
nordic_counts <- cbind(Gene = rownames(nordic_counts), nordic_counts)

out_path <- file.path(OUT_SPLIT, "MouseGlom_VASN_KO.csv")
write_csv(as.data.frame(nordic_counts), out_path)
cat(sprintf("  Saved: %s (%d genes)\n", out_path, nrow(agg)))

cat("\nDone.\n")
