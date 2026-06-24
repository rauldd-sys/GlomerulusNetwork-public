#!/usr/bin/env Rscript
# Regenerate the THESIS-matching podocyte DESeq2 full results (log2FC + padj)
# for volcano plots, WITHOUT touching any existing file.
#
# Faithfully reproduces experiments_deseq.R's four per-experiment DESeq2 runs
# (the source of the thesis DEG tables), but:
#   - reads PARCC RSEM from the archive (raw inputs moved there)
#   - bypasses `pepr` by reading the PEP sample_table.csv directly
#   - writes ONLY *_DESeq2_full_results.csv to deseq2_results_thesis/ (new dir)
#
# Verify: DEG counts (padj<0.05 & |log2FC|>1.5) must match the thesis:
#   VASN_KD 14/71  LATS2_OE 17/18  RARRES1_OE 281/334  GPR124_OE 43/6

suppressMessages({
  library(DESeq2); library(tximport)
  library(dplyr); library(tibble); library(readr)
})

ROOT  <- "/projects/mending/Raul/GlomerulusNetwork/data/podocyte_data"
ARCH  <- "/projects/mending/Raul/GlomerulusNetwork/archive/_archive_data_old_layout"
GEO   <- file.path(ROOT, "geo_downloads")
OUT   <- file.path(ROOT, "deseq2_results_thesis")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

CACHE <- read_tsv(file.path(GEO, "gene_id_to_symbol_cache.tsv"), show_col_types = FALSE) %>%
  rename(ensembl_gene_id = raw_id, hgnc_symbol = symbol) %>%
  mutate(ensembl_gene_id = as.character(ensembl_gene_id))

# ---- shared helper: results -> Gene/stats/Binarized, write full results ----
finish <- function(res, annot, out_name) {
  df <- as.data.frame(res) %>%
    rownames_to_column("ensembl_gene_id") %>%
    mutate(Binarized = case_when(
      padj < 0.05 & log2FoldChange >  1.5 ~ 1,
      padj < 0.05 & log2FoldChange < -1.5 ~ 0,
      TRUE ~ NA_real_
    )) %>%
    left_join(annot, by = "ensembl_gene_id") %>%
    mutate(Gene = make.unique(coalesce(na_if(hgnc_symbol, ""), ensembl_gene_id))) %>%
    select(Gene, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj, Binarized)
  write_csv(df, file.path(OUT, out_name))
  n <- df %>% filter(!is.na(Binarized))
  cat(sprintf("  %-26s  up=%d down=%d total=%d\n", out_name,
              sum(n$Binarized == 1), sum(n$Binarized == 0), nrow(n)))
  invisible(df)
}

# ============================ 1. PARCC / VASN_KD ============================
# THESIS SOURCE = the vendor DESeq2 report (Report_A, all 8 samples), NOT a local
# RSEM re-run. A local 6-sample tximport re-run does NOT match the thesis (the
# DESeq2-version-sensitive length-offset path gives 11/124 vs thesis 14/71); the
# vendor table reproduces the thesis total (85 DEGs). Use the vendor xlsx.
cat("VASN_KD (PARCC, vendor Report_A xlsx)\n")
suppressMessages(library(readxl))
vend <- read_excel(file.path(ROOT, "raw",
  "A_NGS21-103_Human_podocyte_VasnKO_vs_CT.xlsx"), sheet = 1)
res <- vend %>%
  mutate(
    Gene = make.unique(coalesce(na_if(as.character(hgnc_symbol), ""),
                                as.character(ensembl_gene_id))),
    Binarized = case_when(
      padj < 0.05 & log2FoldChange >  1.5 ~ 1,
      padj < 0.05 & log2FoldChange < -1.5 ~ 0,
      TRUE ~ NA_real_)) %>%
  select(Gene, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj, Binarized)
write_csv(res, file.path(OUT, "VASN_KD_DESeq2_full_results.csv"))
cat(sprintf("  %-26s  up=%d down=%d total=%d\n", "VASN_KD_DESeq2_full_results.csv",
            sum(res$Binarized == 1, na.rm = TRUE), sum(res$Binarized == 0, na.rm = TRUE),
            sum(!is.na(res$Binarized))))

# ---- helper for GEO NCBI raw-count matrices + PEP sample_table ----
run_geo <- function(gse, counts_file, id_col, keep_samples, treated_label, out_name) {
  st <- read_csv(file.path(GEO, gse, "pep/sample_table.csv"), show_col_types = FALSE) %>%
    mutate(sample_name = tolower(sample_name), annotation = as.character(annotation))
  if (!is.null(keep_samples)) st <- st %>% filter(sample_name %in% keep_samples)
  meta <- st %>%
    transmute(sigid, condition = if_else(annotation == "1", "Control", treated_label)) %>%
    column_to_rownames("sigid")
  meta$condition <- factor(meta$condition, levels = c("Control", treated_label))
  counts <- read_tsv(file.path(GEO, gse, counts_file), show_col_types = FALSE) %>%
    column_to_rownames(id_col) %>% as.matrix()
  counts <- round(counts[, rownames(meta)]); storage.mode(counts) <- "integer"
  dds <- DESeq(DESeqDataSetFromMatrix(counts, colData = meta, design = ~condition))
  finish(results(dds), CACHE, out_name)
}

# ============================ 2. LATS2_OE ============================
cat("LATS2_OE (GSE114987)\n")
run_geo("GSE114987", "GSE114987_raw_counts_GRCh38.p13_NCBI.tsv", "GeneID",
        NULL, "LATS2_OE", "LATS2_OE_DESeq2_full_results.csv")

# ============================ 3. RARRES1_OE (OE arm only) ============================
cat("RARRES1_OE (GSE151484, con1-3 vs ove1-3)\n")
run_geo("GSE151484", "GSE151484_raw_counts_GRCh38.p13_NCBI.tsv", "GeneID",
        c("con1","con2","con3","ove1","ove2","ove3"), "RARRES1_OE",
        "RARRES1_OE_DESeq2_full_results.csv")

# ============================ 4. GPR124_OE (featureCounts) ============================
cat("GPR124_OE (GSE280773, featureCounts)\n")
fc <- read_tsv(file.path(GEO, "GSE280773/featureCounts_deseq2.txt"),
               comment = "#", show_col_types = FALSE)
counts <- fc %>% select(-Chr, -Start, -End, -Strand, -Length) %>%
  rename_with(~ sub(".*/hisat2/(.*)\\.markdup\\.sorted\\.bam", "\\1", .x), .cols = -Geneid) %>%
  column_to_rownames("Geneid") %>% as.matrix()
counts <- round(counts); storage.mode(counts) <- "integer"
meta <- data.frame(
  condition = factor(c("Control","Control","Control","GPR124_OE","GPR124_OE","GPR124_OE"),
                     levels = c("Control", "GPR124_OE")),
  row.names = c("NC-C1","NC-C2","NC-C3","OE-C1","OE-C2","OE-C3"))
counts <- counts[, rownames(meta)]
dds <- DESeq(DESeqDataSetFromMatrix(counts, colData = meta, design = ~condition))
finish(results(dds), CACHE, "GPR124_OE_DESeq2_full_results.csv")

cat("\nDone. Thesis targets: VASN 14/71  LATS2 17/18  RARRES1_OE 281/334  GPR124 43/6\n")
cat("Output:", OUT, "\n")
