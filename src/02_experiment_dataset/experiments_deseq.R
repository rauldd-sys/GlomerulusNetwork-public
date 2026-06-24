library(DESeq2)
library(tximport)
library(ggplot2)
library(dplyr)
library(tibble)
library(pepr)
library(readr)
library(readxl)
library(purrr)
library(janitor)
library(sva)

# =============================================================================
# Binarization of the Experimental Dataset
# =============================================================================

# -----------------------------------------------------------------------------
# 1. PARCC Dataset
# -----------------------------------------------------------------------------

## 1.1 Dataset Retrieval and Metadata Preparation

# --- Annotation map from the normalised matrix (ENSEMBL <-> HGNC) ---
ngs21 <- read_tsv(
  "../../data/PARCC/NGS21-103_Human_podocyte_VasnKO_vs_CT_ensemblGRCh38r101_deseq2_NormalizedMatrix.tsv",
  show_col_types = FALSE
)
annotation_map <- as.data.frame(ngs21[, c("ensembl_gene_id", "hgnc_symbol")])

# --- Load RSEM expected counts via tximport ---
rsem_dir <- "../../data/PARCC/raw/Donnees RSEM brutes NGS21-103 shVASN Humain"
rsem_files <- c(
  Scramble_1 = file.path(rsem_dir, "Scramble_1_S11.resultsRSEM.genes.results"),
  Scramble_3 = file.path(rsem_dir, "Scramble_3_S13.resultsRSEM.genes.results"),
  Scramble_4 = file.path(rsem_dir, "Scramble_4_S14.resultsRSEM.genes.results"),
  `SH.Vasn_1` = file.path(rsem_dir, "SH-Vasn_1_S15.resultsRSEM.genes.results"),
  `SH.Vasn_2` = file.path(rsem_dir, "SH-Vasn_2_S16.resultsRSEM.genes.results"),
  `SH.Vasn_3` = file.path(rsem_dir, "SH-Vasn_3_S17.resultsRSEM.genes.results")
)

txi_PARCC <- tximport(rsem_files, type = "rsem", txIn = FALSE, txOut = FALSE)

# Remove genes with zero effective length (causes DESeqDataSetFromTximport to fail)
keep <- apply(txi_PARCC$length, 1, function(row) all(row > 0))
txi_PARCC$abundance <- txi_PARCC$abundance[keep, ]
txi_PARCC$counts <- txi_PARCC$counts[keep, ]
txi_PARCC$length <- txi_PARCC$length[keep, ]

# Keep integer counts for Section 5 (Control dataset merge)
counts_PARCC <- round(txi_PARCC$counts)
storage.mode(counts_PARCC) <- "integer"

head(txi_PARCC$counts)

# Define experimental metadata
sample_cols <- colnames(txi_PARCC$counts)
metadata_PARCC <- data.frame(
  condition = factor(c(rep("Control", 3), rep("VASN_KO", 3)), levels = c("Control", "VASN_KO")),
  row.names = sample_cols
)
metadata_PARCC

## 1.2 DESeq2 Analysis

dds_PARCC <- DESeqDataSetFromTximport(txi_PARCC, colData = metadata_PARCC, design = ~condition)
dds_PARCC <- DESeq(dds_PARCC)
res_PARCC <- results(dds_PARCC)
res_PARCC <- res_PARCC[order(res_PARCC$padj), ]
head(res_PARCC)

# Extract properly normalised counts for NORDic binarization
norm_counts_PARCC <- counts(dds_PARCC, normalized = TRUE) %>%
  as.data.frame() %>%
  rownames_to_column("ensembl_gene_id") %>%
  left_join(annotation_map, by = "ensembl_gene_id") %>%
  mutate(Gene = make.unique(coalesce(na_if(hgnc_symbol, ""), ensembl_gene_id))) %>%
  select(Gene, everything(), -ensembl_gene_id, -hgnc_symbol) %>%
  column_to_rownames("Gene")

write_csv(
  norm_counts_PARCC %>% rownames_to_column("Gene"),
  "../../models/podocyte/normalized_counts/NGS21-103_PARCC_normalized_counts.csv"
)

# rlog on raw counts (blind to design) for batch-effect QC PCA
rld_PARCC <- rlog(dds_PARCC, blind = TRUE)
pca_plot_PARCC <- plotPCA(rld_PARCC, intgroup = "condition")
print(pca_plot_PARCC)
dir.create("../../data/podocyte_data/rlog_counts", showWarnings = FALSE, recursive = TRUE)
ggsave("../../data/podocyte_data/rlog_counts/NGS21-103_PARCC_PCA.png", plot = pca_plot_PARCC, width = 6, height = 4)

rlog_PARCC <- assay(rld_PARCC) %>%
  as.data.frame() %>%
  rownames_to_column("ensembl_gene_id") %>%
  left_join(annotation_map, by = "ensembl_gene_id") %>%
  mutate(Gene = make.unique(coalesce(na_if(hgnc_symbol, ""), ensembl_gene_id))) %>%
  select(Gene, everything(), -ensembl_gene_id, -hgnc_symbol)
dir.create("../../data/podocyte_data/rlog_counts", showWarnings = FALSE, recursive = TRUE)
write_csv(rlog_PARCC, "../../data/podocyte_data/rlog_counts/NGS21-103_PARCC_rlog.csv")

## 1.3 Binarize the results based on an adjusted p-value threshold of 0.05

res_PARCC <- as.data.frame(res_PARCC) %>%
  rownames_to_column("ensembl_gene_id") %>%
  mutate(Binarized = case_when(
    padj < 0.05 & log2FoldChange > 1.5 ~ 1,
    padj < 0.05 & log2FoldChange < -1.5 ~ 0,
    TRUE ~ NA_real_
  )) %>%
  left_join(annotation_map, by = "ensembl_gene_id") %>%
  mutate(Gene = coalesce(na_if(hgnc_symbol, ""), ensembl_gene_id))

# Export full DESeq2 results (before dropping columns)
write_csv(
  res_PARCC %>% select(Gene, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj, Binarized),
  "../../data/podocyte_data/deseq2_results/VASN_KD_DESeq2_full_results.csv"
)

res_PARCC <- res_PARCC %>% select(Gene, Binarized)

count(res_PARCC[!is.na(res_PARCC$Binarized), ])

head(res_PARCC)

## 1.4 Creation of the NORDIC METADA for the PARCC dataset

# Create the metadata annotation necessary for NORDic Processing
metadata_NORDIC_PARCC <- data.frame(
  Gene = c("annotation", "perturbed", "perturbation", "cell_line", "sigid"),
  PARCC = c("2", "VASN", "KD", "Pod1", "NGS21-103"),
  stringsAsFactors = FALSE
)
print(metadata_NORDIC_PARCC)

# Add it to the DESeq2 binarized results and export
res_PARCC_export <- res_PARCC %>%
  mutate(PARCC = ifelse(is.na(Binarized), "", as.character(Binarized))) %>%
  select(Gene, PARCC)

parcc_with_metadata <- bind_rows(metadata_NORDIC_PARCC, res_PARCC_export)

colnames(parcc_with_metadata) <- c("", "PARCC")

write_csv(parcc_with_metadata, "../../data/PARCC/PARCC_DESeq2_podocyte_results_binarized.csv")

# -----------------------------------------------------------------------------
# 2. Geo Dataset: GSE114987
# -----------------------------------------------------------------------------

## 2.1 Dataset Retrieval and Metadata Preparation

# Add the project metadata information from PEPR
projLATS2 <- pepr::Project("../../data/geo_downloads/GSE114987/pep/project_config.yaml")
metaLATS2 <- pepr::sampleTable(projLATS2)

metaLATS2 <- metaLATS2 %>%
  select(sample_name, annotation, perturbed, perturbation, cell_line, sigid)

# Define metadata for deseq2 analysis
metadata_LATS2 <- metaLATS2 %>%
  select(sigid, annotation) %>%
  mutate(annotation = as.character(annotation)) %>%
  mutate(annotation = case_when(
    annotation %in% c("1", 1) ~ "Control",
    annotation %in% c("2", 2) ~ "LATS2_OE",
    TRUE ~ annotation
  )) %>%
  rename(condition = annotation) %>%
  column_to_rownames("sigid")

metadata_LATS2$condition <- factor(metadata_LATS2$condition, levels = c("Control", "LATS2_OE"))
print(metadata_LATS2)
# Load the data
geoLATS2 <- read_tsv(
  "../../data/geo_downloads/GSE114987/GSE114987_raw_counts_GRCh38.p13_NCBI.tsv",
  show_col_types = FALSE
)

# Check the structure of the data
str(geoLATS2)
head(geoLATS2)

# Prepare counts matrix matching the metadata samples
counts_LATS2 <- geoLATS2 %>%
  column_to_rownames("GeneID") %>%
  as.matrix()

missing_samples <- setdiff(rownames(metadata_LATS2), colnames(counts_LATS2))
if (length(missing_samples) > 0) {
  stop("Missing samples in counts matrix: ", paste(missing_samples, collapse = ", "))
}

counts_LATS2 <- counts_LATS2[, rownames(metadata_LATS2)]
counts_LATS2 <- round(counts_LATS2)
storage.mode(counts_LATS2) <- "integer"

## 2.2 DESeq2 Analysis

dds_LATS2 <- DESeqDataSetFromMatrix(countData = counts_LATS2, colData = metadata_LATS2, design = ~condition)
dds_LATS2 <- DESeq(dds_LATS2)
norm_counts_LATS2 <- counts(dds_LATS2, normalized = TRUE)
head(norm_counts_LATS2)
res_LATS2 <- results(dds_LATS2)
res_LATS2 <- res_LATS2[order(res_LATS2$padj), ]
head(res_LATS2)

# Binarize the results based on an adjusted p-value threshold of 0.05
# Load the annotation file and normalize column names
annotation_LATS2 <- read_tsv(
  "../../data/geo_downloads/gene_id_to_symbol_cache.tsv",
  show_col_types = FALSE
) %>%
  rename(ensembl_gene_id = raw_id, hgnc_symbol = symbol) %>%
  mutate(ensembl_gene_id = as.character(ensembl_gene_id))

res_LATS2 <- as.data.frame(res_LATS2) %>%
  rownames_to_column("ensembl_gene_id") %>%
  mutate(Binarized = case_when(
    padj < 0.05 & log2FoldChange > 1.5 ~ 1,
    padj < 0.05 & log2FoldChange < -1.5 ~ 0,
    TRUE ~ NA_real_
  )) %>%
  left_join(annotation_LATS2, by = "ensembl_gene_id") %>%
  mutate(Gene = coalesce(na_if(hgnc_symbol, ""), ensembl_gene_id)) %>%
  mutate(Gene = make.unique(Gene))

# Export full DESeq2 results (before dropping columns)
write_csv(
  res_LATS2 %>% select(Gene, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj, Binarized),
  "../../data/podocyte_data/deseq2_results/LATS2_OE_DESeq2_full_results.csv"
)

res_LATS2 <- res_LATS2 %>% select(Gene, Binarized)
count(res_LATS2[!is.na(res_LATS2$Binarized), ])

head(res_LATS2)

## 2.3 Annotation of gene ID to gene symbol

# Merge the annotation with the DESeq2 results and fall back to the original ID when no symbol exists
# (already applied above during binarization)

## Annotate the normalized counts with gene symbols as well for future use
norm_counts_LATS2 <- as.data.frame(norm_counts_LATS2) %>%
  rownames_to_column("ensembl_gene_id") %>%
  left_join(annotation_LATS2, by = "ensembl_gene_id") %>%
  mutate(
    Gene = make.unique(coalesce(na_if(hgnc_symbol, ""), ensembl_gene_id))
  ) %>%
  select(Gene, everything(), -ensembl_gene_id, -hgnc_symbol) %>%
  column_to_rownames("Gene")

head(norm_counts_LATS2)

write_csv(
  norm_counts_LATS2 %>% rownames_to_column("Gene"),
  "../../models/podocyte/normalized_counts/GSE114987_LATS2_normalized_counts.csv"
)

# rlog on raw counts (blind to design) for batch-effect QC PCA
rld_LATS2 <- rlog(dds_LATS2, blind = TRUE)
pca_plot_LATS2 <- plotPCA(rld_LATS2, intgroup = "condition")
print(pca_plot_LATS2)
dir.create("../../data/podocyte_data/rlog_counts", showWarnings = FALSE, recursive = TRUE)
ggsave("../../data/podocyte_data/rlog_counts/GSE114987_LATS2_PCA.png", plot = pca_plot_LATS2, width = 6, height = 4)

rlog_LATS2 <- assay(rld_LATS2) %>%
  as.data.frame() %>%
  rownames_to_column("ensembl_gene_id") %>%
  left_join(annotation_LATS2, by = "ensembl_gene_id") %>%
  mutate(Gene = make.unique(coalesce(na_if(hgnc_symbol, ""), ensembl_gene_id))) %>%
  select(Gene, everything(), -ensembl_gene_id, -hgnc_symbol)
dir.create("../../data/podocyte_data/rlog_counts", showWarnings = FALSE, recursive = TRUE)
write_csv(rlog_LATS2, "../../data/podocyte_data/rlog_counts/GSE114987_LATS2_rlog.csv")

## 2.4 Creation of the NORDIC METADA for the LATS2 dataset

# Create the metadata annotation necessary for NORDic Processing
metadata_NORDIC_LATS2 <- data.frame(
  Gene = c("annotation", "perturbed", "perturbation", "cell_line", "sigid"),
  LATS2 = c("2", "LATS2", "OE", "Pod2", "GSE114987"),
  stringsAsFactors = FALSE
)
print(metadata_NORDIC_LATS2)
# Add it to the DESeq2 binarized results and export
res_LATS2_export <- res_LATS2 %>%
  mutate(LATS2 = ifelse(is.na(Binarized), "", as.character(Binarized))) %>%
  select(Gene, LATS2)
lats2_with_metadata <- bind_rows(metadata_NORDIC_LATS2, res_LATS2_export)
colnames(lats2_with_metadata) <- c("", "LATS2")
write_csv(lats2_with_metadata, "../../data/geo_downloads/GSE114987/GSE114987_DESeq2_podocyte_results_binarized.csv")

# -----------------------------------------------------------------------------
# 3. GEO Dataset: GSE151484
# -----------------------------------------------------------------------------

## 3.1 Dataset Retrieval and Metadata Preparation

# Add the project metadata information from PEPR
projRARRES1 <- pepr::Project("../../data/geo_downloads/GSE151484/pep/project_config.yaml")
metaRARRES1 <- pepr::sampleTable(projRARRES1)
metaRARRES1 <- metaRARRES1 %>%
  select(sample_name, annotation, perturbed, perturbation, cell_line, sigid)

# Only the OE arm of GSE151484 is retained (CON1-3 vs OVE1-3).
# The KD arm (GIPZ/shRNA, vehicle and TNFa) is excluded from all analyses.

metaRARRES1 <- metaRARRES1 %>%
  mutate(
    sample_name = tolower(sample_name),
    annotation = as.character(annotation)
  )

oe_samples <- c(paste0("con", 1:3), paste0("ove", 1:3))

metadata_RARRES1_OE <- metaRARRES1 %>%
  filter(sample_name %in% oe_samples) %>%
  transmute(
    sigid,
    condition = if_else(annotation == "1", "Control", "RARRES1_OE")
  ) %>%
  column_to_rownames("sigid")
metadata_RARRES1_OE$condition <- factor(metadata_RARRES1_OE$condition, levels = c("Control", "RARRES1_OE"))
metadata_RARRES1_OE

# Load the data
geoRARRES1 <- read_tsv(
  "../../data/geo_downloads/GSE151484/GSE151484_raw_counts_GRCh38.p13_NCBI.tsv",
  show_col_types = FALSE
)
str(geoRARRES1)
head(geoRARRES1)

counts_RARRES1 <- geoRARRES1 %>%
  column_to_rownames("GeneID") %>%
  as.matrix()
counts_RARRES1 <- round(counts_RARRES1)
storage.mode(counts_RARRES1) <- "integer"

needed_samples <- rownames(metadata_RARRES1_OE)
missing_counts <- setdiff(needed_samples, colnames(counts_RARRES1))
if (length(missing_counts) > 0) {
  stop("Missing samples in counts matrix: ", paste(missing_counts, collapse = ", "))
}

annotation_RARRES1 <- read_tsv(
  "../../data/geo_downloads/gene_id_to_symbol_cache.tsv",
  show_col_types = FALSE
) %>%
  rename(ensembl_gene_id = raw_id, hgnc_symbol = symbol) %>%
  mutate(ensembl_gene_id = as.character(ensembl_gene_id))

## 3.2 RARRES1 Overexpression (OVE) vs Controls (CON)

counts_RARRES1_OE <- counts_RARRES1[, rownames(metadata_RARRES1_OE)]

dds_RARRES1_OE <- DESeqDataSetFromMatrix(
  countData = counts_RARRES1_OE,
  colData = metadata_RARRES1_OE,
  design = ~condition
)
dds_RARRES1_OE <- DESeq(dds_RARRES1_OE)
res_RARRES1_OE <- results(dds_RARRES1_OE)
res_RARRES1_OE <- res_RARRES1_OE[order(res_RARRES1_OE$padj), ]
head(res_RARRES1_OE)

norm_counts_RARRES1_OE <- counts(dds_RARRES1_OE, normalized = TRUE) %>%
  as.data.frame() %>%
  rownames_to_column("ensembl_gene_id") %>%
  left_join(annotation_RARRES1, by = "ensembl_gene_id") %>%
  mutate(Gene = make.unique(coalesce(na_if(hgnc_symbol, ""), ensembl_gene_id))) %>%
  select(Gene, everything(), -ensembl_gene_id, -hgnc_symbol) %>%
  column_to_rownames("Gene")

write_csv(
  norm_counts_RARRES1_OE %>% rownames_to_column("Gene"),
  "../../models/podocyte/normalized_counts/GSE151484_RARRES1_OE_normalized_counts.csv"
)

# rlog on raw counts (blind to design) for batch-effect QC PCA
rld_RARRES1_OE <- rlog(dds_RARRES1_OE, blind = TRUE)
pca_plot_RARRES1_OE <- plotPCA(rld_RARRES1_OE, intgroup = "condition")
print(pca_plot_RARRES1_OE)
dir.create("../../data/podocyte_data/rlog_counts", showWarnings = FALSE, recursive = TRUE)
ggsave("../../data/podocyte_data/rlog_counts/GSE151484_RARRES1_OE_PCA.png", plot = pca_plot_RARRES1_OE, width = 6, height = 4)

rlog_RARRES1_OE <- assay(rld_RARRES1_OE) %>%
  as.data.frame() %>%
  rownames_to_column("ensembl_gene_id") %>%
  left_join(annotation_RARRES1, by = "ensembl_gene_id") %>%
  mutate(Gene = make.unique(coalesce(na_if(hgnc_symbol, ""), ensembl_gene_id))) %>%
  select(Gene, everything(), -ensembl_gene_id, -hgnc_symbol)
dir.create("../../data/podocyte_data/rlog_counts", showWarnings = FALSE, recursive = TRUE)
write_csv(rlog_RARRES1_OE, "../../data/podocyte_data/rlog_counts/GSE151484_RARRES1_OE_rlog.csv")

res_RARRES1_OE <- as.data.frame(res_RARRES1_OE) %>%
  rownames_to_column("ensembl_gene_id") %>%
  mutate(Binarized = case_when(
    padj < 0.05 & log2FoldChange > 1.5 ~ 1,
    padj < 0.05 & log2FoldChange < -1.5 ~ 0,
    TRUE ~ NA_real_
  )) %>%
  left_join(annotation_RARRES1, by = "ensembl_gene_id") %>%
  mutate(Gene = make.unique(coalesce(na_if(hgnc_symbol, ""), ensembl_gene_id)))

# Export full DESeq2 results (before dropping columns)
write_csv(
  res_RARRES1_OE %>% select(Gene, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj, Binarized),
  "../../data/podocyte_data/deseq2_results/RARRES1_OE_DESeq2_full_results.csv"
)

res_RARRES1_OE <- res_RARRES1_OE %>% select(Gene, Binarized)
count(res_RARRES1_OE[!is.na(res_RARRES1_OE$Binarized), ])
head(res_RARRES1_OE)

metadata_NORDIC_RARRES1_OE <- data.frame(
  Gene = c("annotation", "perturbed", "perturbation", "cell_line", "sigid"),
  RARRES1_OE = c("2", "RARRES1", "OE", "Pod3", "GSE151484_OE"),
  stringsAsFactors = FALSE
)
res_RARRES1_OE_export <- res_RARRES1_OE %>%
  mutate(RARRES1_OE = ifelse(is.na(Binarized), "", as.character(Binarized))) %>%
  select(Gene, RARRES1_OE)

rarres1_oe_with_metadata <- bind_rows(metadata_NORDIC_RARRES1_OE, res_RARRES1_OE_export)
colnames(rarres1_oe_with_metadata) <- c("", "RARRES1_OE")
write_csv(rarres1_oe_with_metadata, "../../data/geo_downloads/GSE151484/GSE151484_RARRES1_OE_DESeq2_podocyte_results_binarized.csv")

# Compare existantance of degs in the network
nodes_network <- read_csv(
  "../../data/fsgs_meta-degs/FSGSmeta-DEGs-node.csv",
  col_names = "Gene",
  show_col_types = FALSE
)

hits <- intersect(nodes_network$Gene, res_RARRES1_OE$Gene[!is.na(res_RARRES1_OE$Binarized)])
length(hits)

# -----------------------------------------------------------------------------
# 4. GEO dataset: GSE280773
# -----------------------------------------------------------------------------

# Load featureCounts output (skip the first comment line)
fc_raw <- read_tsv(
  "../../data/geo_downloads/GSE280773/featureCounts_deseq2.txt",
  comment = "#",
  show_col_types = FALSE
)

# Clean up: drop annotation columns, rename BAM paths to sample names
counts_GPR124 <- fc_raw %>%
  select(-Chr, -Start, -End, -Strand, -Length) %>%
  rename_with(
    ~ sub(".*/hisat2/(.*)\\.markdup\\.sorted\\.bam", "\\1", .x),
    .cols = -Geneid
  ) %>%
  column_to_rownames("Geneid") %>%
  as.matrix()

counts_GPR124 <- round(counts_GPR124)
storage.mode(counts_GPR124) <- "integer"

head(counts_GPR124)
colnames(counts_GPR124)

annotation_GPR124 <- read_tsv(
  "../../data/geo_downloads/gene_id_to_symbol_cache.tsv",
  show_col_types = FALSE
) %>%
  rename(ensembl_gene_id = raw_id, hgnc_symbol = symbol) %>%
  mutate(ensembl_gene_id = as.character(ensembl_gene_id))

# Build metadata: NC-C = Control, OE-C = GPR124_OE
metadata_GPR124 <- data.frame(
  condition = factor(
    c("Control", "Control", "Control", "GPR124_OE", "GPR124_OE", "GPR124_OE"),
    levels = c("Control", "GPR124_OE")
  ),
  row.names = c("NC-C1", "NC-C2", "NC-C3", "OE-C1", "OE-C2", "OE-C3")
)
print(metadata_GPR124)

dds_GPR124 <- DESeqDataSetFromMatrix(
  countData = counts_GPR124,
  colData = metadata_GPR124,
  design = ~condition
)
dds_GPR124 <- DESeq(dds_GPR124)
res_GPR124 <- results(dds_GPR124)
res_GPR124 <- res_GPR124[order(res_GPR124$padj), ]
head(res_GPR124)

norm_counts_GPR124 <- counts(dds_GPR124, normalized = TRUE) %>%
  as.data.frame() %>%
  rownames_to_column("ensembl_gene_id") %>%
  left_join(annotation_GPR124, by = "ensembl_gene_id") %>%
  mutate(Gene = make.unique(coalesce(na_if(hgnc_symbol, ""), ensembl_gene_id))) %>%
  select(Gene, everything(), -ensembl_gene_id, -hgnc_symbol) %>%
  column_to_rownames("Gene")

write_csv(
  norm_counts_GPR124 %>% rownames_to_column("Gene"),
  "../../models/podocyte/normalized_counts/GSE280773_GPR124_normalized_counts.csv"
)

# rlog on raw counts (blind to design) for batch-effect QC PCA
rld_GPR124 <- rlog(dds_GPR124, blind = TRUE)
pca_plot_GPR124 <- plotPCA(rld_GPR124, intgroup = "condition")
print(pca_plot_GPR124)
dir.create("../../data/podocyte_data/rlog_counts", showWarnings = FALSE, recursive = TRUE)
ggsave("../../data/podocyte_data/rlog_counts/GSE280773_GPR124_PCA.png", plot = pca_plot_GPR124, width = 6, height = 4)

rlog_GPR124 <- assay(rld_GPR124) %>%
  as.data.frame() %>%
  rownames_to_column("ensembl_gene_id") %>%
  left_join(annotation_GPR124, by = "ensembl_gene_id") %>%
  mutate(Gene = make.unique(coalesce(na_if(hgnc_symbol, ""), ensembl_gene_id))) %>%
  select(Gene, everything(), -ensembl_gene_id, -hgnc_symbol)
dir.create("../../data/podocyte_data/rlog_counts", showWarnings = FALSE, recursive = TRUE)
write_csv(rlog_GPR124, "../../data/podocyte_data/rlog_counts/GSE280773_GPR124_rlog.csv")

res_GPR124 <- as.data.frame(res_GPR124) %>%
  rownames_to_column("ensembl_gene_id") %>%
  mutate(Binarized = case_when(
    padj < 0.05 & log2FoldChange > 1.5 ~ 1,
    padj < 0.05 & log2FoldChange < -1.5 ~ 0,
    TRUE ~ NA_real_
  )) %>%
  left_join(annotation_GPR124, by = "ensembl_gene_id") %>%
  mutate(Gene = make.unique(coalesce(na_if(hgnc_symbol, ""), ensembl_gene_id)))

# Export full DESeq2 results (before dropping columns)
write_csv(
  res_GPR124 %>% select(Gene, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj, Binarized),
  "../../data/podocyte_data/deseq2_results/GPR124_OE_DESeq2_full_results.csv"
)

res_GPR124 <- res_GPR124 %>% select(Gene, Binarized)
count(res_GPR124[!is.na(res_GPR124$Binarized), ])
head(res_GPR124)

metadata_NORDIC_GPR124 <- data.frame(
  Gene = c("annotation", "perturbed", "perturbation", "cell_line", "sigid"),
  GPR124_OE = c("2", "GPR124", "OE", "Pod4", "GSE280773_GPR124_OE"),
  stringsAsFactors = FALSE
)
res_GPR124_export <- res_GPR124 %>%
  mutate(GPR124_OE = ifelse(is.na(Binarized), "", as.character(Binarized))) %>%
  select(Gene, GPR124_OE)

gpr124_with_metadata <- bind_rows(metadata_NORDIC_GPR124, res_GPR124_export)
colnames(gpr124_with_metadata) <- c("", "GPR124_OE")
write_csv(gpr124_with_metadata, "../../data/geo_downloads/GSE280773/GSE280773_GPR124_OE_DESeq2_podocyte_results_binarized.csv")

# -----------------------------------------------------------------------------
# 5. Creation of the Control dataset
# -----------------------------------------------------------------------------

# Sample group vectors (from metadata objects loaded in sections 1-3)
ctrl_PARCC <- make.names(c("Scramble_1", "Scramble_3", "Scramble_4"))
exp_PARCC <- make.names(c("SH-Vasn_1", "SH-Vasn_2", "SH-Vasn_3"))

ctrl_LATS2 <- rownames(metadata_LATS2)[metadata_LATS2$condition == "Control"]
exp_LATS2 <- rownames(metadata_LATS2)[metadata_LATS2$condition == "LATS2_OE"]

# RARRES1: only the OE arm is retained (KD vehicle and TNFa excluded entirely)
ctrl_RARRES1 <- rownames(metadata_RARRES1_OE)[metadata_RARRES1_OE$condition == "Control"]
exp_RARRES1 <- rownames(metadata_RARRES1_OE)[metadata_RARRES1_OE$condition == "RARRES1_OE"]

# GPR124: 3 control + 3 treated
ctrl_GPR124 <- c("NC-C1", "NC-C2", "NC-C3")
exp_GPR124 <- c("OE-C1", "OE-C2", "OE-C3")

# Build per-dataset count data frames keeping original gene IDs as rownames

# PARCC: use raw RSEM counts (counts_PARCC built in section 1.1, ENSEMBL IDs as rownames)
df_PARCC <- as.data.frame(counts_PARCC[, c(ctrl_PARCC, exp_PARCC)])

# LATS2: gene IDs are NCBI GeneIDs
df_LATS2 <- geoLATS2 %>%
  column_to_rownames("GeneID") %>%
  select(all_of(c(ctrl_LATS2, exp_LATS2)))
df_LATS2 <- round(df_LATS2)

# RARRES1: gene IDs are NCBI GeneIDs
df_RARRES1 <- geoRARRES1 %>%
  column_to_rownames("GeneID") %>%
  select(all_of(c(ctrl_RARRES1, exp_RARRES1)))
df_RARRES1 <- round(df_RARRES1)

# GPR124: Ensembl gene IDs as rownames
df_GPR124 <- as.data.frame(counts_GPR124[, c(ctrl_GPR124, exp_GPR124)])

# Convert rownames to HGNC symbols to create a common merge key.
# PARCC uses ENSEMBL IDs; GEO datasets use NCBI GeneIDs.
# HGNC symbols are the only common identifier available across all four datasets.
# Uses annotation objects loaded in sections 1-4.
apply_hgnc <- function(df, annotation_df) {
  ids <- rownames(df)
  symbols <- annotation_df$hgnc_symbol[match(as.character(ids), annotation_df$ensembl_gene_id)]
  symbols[is.na(symbols) | symbols == ""] <- ids[is.na(symbols) | symbols == ""]
  df$Gene <- make.unique(symbols)
  df %>% relocate(Gene)
}

df_PARCC_sym <- apply_hgnc(df_PARCC, annotation_map)
df_LATS2_sym <- apply_hgnc(df_LATS2, annotation_LATS2)
df_RARRES1_sym <- apply_hgnc(df_RARRES1, annotation_RARRES1)
df_GPR124_sym <- apply_hgnc(df_GPR124, annotation_GPR124)

# Full outer-join on Gene symbol - retains all genes present in any dataset.
# NAs (gene not measured in a given dataset) are replaced with 0.
counts_control_merged <- df_PARCC_sym %>%
  full_join(df_LATS2_sym, by = "Gene") %>%
  full_join(df_RARRES1_sym, by = "Gene") %>%
  full_join(df_GPR124_sym, by = "Gene") %>%
  column_to_rownames("Gene") %>%
  as.matrix()
counts_control_merged[is.na(counts_control_merged)] <- 0L
storage.mode(counts_control_merged) <- "integer"
dim(counts_control_merged)

# Simple two-level metadata: Control vs Experiment (perturbation type ignored)
all_ctrl <- c(ctrl_PARCC, ctrl_LATS2, ctrl_RARRES1, ctrl_GPR124)
all_exp <- c(exp_PARCC, exp_LATS2, exp_RARRES1, exp_GPR124)

metadata_control <- data.frame(
  condition = factor(
    c(
      rep("Control", length(all_ctrl)),
      rep("Experiment", length(all_exp))
    ),
    levels = c("Control", "Experiment")
  ),
  row.names = c(all_ctrl, all_exp)
)
table(metadata_control$condition)

# ---------------------------------------------------------------------------
# ComBat-seq batch correction across the 4 source studies.
# Batch = study of origin (PARCC, LATS2, RARRES1, GPR124). Group = Control vs
# Experiment, supplied so ComBat-seq preserves the biological signal while
# removing study-level technical effects.
# ---------------------------------------------------------------------------
counts_control_ordered <- counts_control_merged[, rownames(metadata_control)]

batch_PARCC_samples <- c(ctrl_PARCC, exp_PARCC)
batch_LATS2_samples <- c(ctrl_LATS2, exp_LATS2)
batch_RARRES1_samples <- c(ctrl_RARRES1, exp_RARRES1)
batch_GPR124_samples <- c(ctrl_GPR124, exp_GPR124)

batch_control <- case_when(
  rownames(metadata_control) %in% batch_PARCC_samples ~ 1L,
  rownames(metadata_control) %in% batch_LATS2_samples ~ 2L,
  rownames(metadata_control) %in% batch_RARRES1_samples ~ 3L,
  rownames(metadata_control) %in% batch_GPR124_samples ~ 4L
)
stopifnot(!any(is.na(batch_control)))
table(batch_control, metadata_control$condition)

# Genes to always preserve regardless of batch sparsity.
# Add any perturbed gene that is only expressed in its own dataset.
force_keep_genes <- c("GPR124", "RARRES1", "VASN", "LATS2")

# ComBat-seq requires genes to be non-zero in every batch.
keep_b1 <- apply(counts_control_ordered[, batch_control == 1], 1, function(x) !all(x == 0))
keep_b2 <- apply(counts_control_ordered[, batch_control == 2], 1, function(x) !all(x == 0))
keep_b3 <- apply(counts_control_ordered[, batch_control == 3], 1, function(x) !all(x == 0))
keep_b4 <- apply(counts_control_ordered[, batch_control == 4], 1, function(x) !all(x == 0))
keep_all <- keep_b1 & keep_b2 & keep_b3 & keep_b4

# Keep genes expressed in at least one batch (or explicitly forced)
# These cannot be batch-corrected but are real signal — save them to re-add afterwards.
keep_any  <- keep_b1 | keep_b2 | keep_b3 | keep_b4
is_forced <- rownames(counts_control_ordered) %in% force_keep_genes
save_mask <- (!keep_all) & (keep_any | is_forced)

rescued_counts   <- counts_control_ordered[save_mask, ]
write_csv(rescued_counts, "../../data/podocyte_data/rescued_counts_from_Cs.csv")
counts_control_ordered <- counts_control_ordered[keep_all, ]

message(sprintf(
  "ComBat-seq input: %d genes. Rescued (single-batch / forced): %d — %s",
  nrow(counts_control_ordered),
  nrow(rescued_counts),
  paste(rownames(rescued_counts)[rownames(rescued_counts) %in% force_keep_genes], collapse = ", ")
))
dim(counts_control_ordered)

combatseq_counts_control <- ComBat_seq(
  counts = counts_control_ordered,
  batch  = batch_control,
  group  = metadata_control$condition,
  shrink = TRUE,
  shrink.disp = TRUE,
  gene.subset.n = 500
)

# Append rescued genes using their original (uncorrected) counts.
# Batch correction is not possible for single-batch genes; original counts are the best estimate.
combatseq_counts_control <- rbind(combatseq_counts_control, rescued_counts)

# Build NORDic-style per-sample metadata for the output:
# each sample column gets annotation (1=control, 2=treated), perturbed gene,
# perturbation type (KD/OE/None), cell_line, and sigid header rows.
combatseq_samples <- colnames(combatseq_counts_control)

perturbed_map <- c(
  setNames(rep("None", length(ctrl_PARCC)), ctrl_PARCC),
  setNames(rep("VASN", length(exp_PARCC)),  exp_PARCC),
  setNames(rep("None", length(ctrl_LATS2)), ctrl_LATS2),
  setNames(rep("LATS2", length(exp_LATS2)), exp_LATS2),
  setNames(rep("None", length(ctrl_RARRES1)),   ctrl_RARRES1),
  setNames(rep("RARRES1", length(exp_RARRES1)), exp_RARRES1),
  setNames(rep("None", length(ctrl_GPR124)),    ctrl_GPR124),
  setNames(rep("GPR124", length(exp_GPR124)),   exp_GPR124)
)
perturbation_map <- c(
  setNames(rep("None", length(ctrl_PARCC)), ctrl_PARCC),
  setNames(rep("KD",   length(exp_PARCC)),  exp_PARCC),
  setNames(rep("None", length(ctrl_LATS2)), ctrl_LATS2),
  setNames(rep("OE",   length(exp_LATS2)),  exp_LATS2),
  setNames(rep("None", length(ctrl_RARRES1)), ctrl_RARRES1),
  setNames(rep("OE",   length(exp_RARRES1)), exp_RARRES1),
  setNames(rep("None", length(ctrl_GPR124)),  ctrl_GPR124),
  setNames(rep("OE",   length(exp_GPR124)),   exp_GPR124)
)
cell_line_map <- c(
  setNames(rep("Pod1", length(c(ctrl_PARCC, exp_PARCC))),     c(ctrl_PARCC, exp_PARCC)),
  setNames(rep("Pod2", length(c(ctrl_LATS2, exp_LATS2))),     c(ctrl_LATS2, exp_LATS2)),
  setNames(rep("Pod3", length(c(ctrl_RARRES1, exp_RARRES1))), c(ctrl_RARRES1, exp_RARRES1)),
  setNames(rep("Pod4", length(c(ctrl_GPR124, exp_GPR124))),   c(ctrl_GPR124, exp_GPR124))
)
annotation_vec <- ifelse(metadata_control[combatseq_samples, "condition"] == "Control", "1", "2")

combatseq_metadata_rows <- tibble(
  Gene = c("annotation", "perturbed", "perturbation", "cell_line", "sigid")
) %>%
  bind_cols(
    as.data.frame(
      rbind(
        annotation   = annotation_vec,
        perturbed    = perturbed_map[combatseq_samples],
        perturbation = perturbation_map[combatseq_samples],
        cell_line    = cell_line_map[combatseq_samples],
        sigid        = combatseq_samples
      ),
      stringsAsFactors = FALSE
    ) %>% setNames(combatseq_samples)
  )

combatseq_counts_df <- as.data.frame(combatseq_counts_control) %>%
  rownames_to_column("Gene") %>%
  mutate(across(-Gene, as.character))

combatseq_with_metadata <- bind_rows(combatseq_metadata_rows, combatseq_counts_df)
colnames(combatseq_with_metadata)[1] <- ""

# Persist ComBat-seq corrected raw counts: combined (with metadata) for diagnostics,
# and a plain gene × sample matrix consumed by normalize_split.R.
dir.create("../../models/podocyte/combatseq_counts", showWarnings = FALSE, recursive = TRUE)
write_csv(
  combatseq_with_metadata,
  "../../models/podocyte/combatseq_counts/control_dataset_combatseq_counts.csv"
)

as.data.frame(combatseq_counts_control) %>%
  rownames_to_column("Gene") %>%
  write_csv("../../models/podocyte/combatseq_counts/combined_counts_matrix.csv")

# Also write to the data/ path consumed by normalize_split.R / the inference sweep
dir.create("../../data/podocyte_data/combatseq_counts", showWarnings = FALSE, recursive = TRUE)
as.data.frame(combatseq_counts_control) %>%
  rownames_to_column("Gene") %>%
  write_csv("../../data/podocyte_data/combatseq_counts/combined_counts_matrix.csv")

message("ComBat-seq output written. Run normalize_split.R to produce per-experiment NORDic CSVs.")

metadata_control$batch <- factor(batch_control)

dds_control <- DESeqDataSetFromMatrix(
  countData = counts_control_ordered,
  colData   = metadata_control,
  design    = ~ batch + condition
)
dds_control <- DESeq(dds_control)
res_control <- results(dds_control)
res_control <- res_control[order(res_control$padj), ]
head(res_control)

# Binarize (padj < 0.05, |log2FC| > 1.5 - consistent with all other sections)
res_control_bin <- as.data.frame(res_control) %>%
  rownames_to_column("Gene") %>%
  mutate(Binarized = case_when(
    padj < 0.05 & log2FoldChange > 1.5 ~ 1,
    padj < 0.05 & log2FoldChange < -1.5 ~ 0,
    TRUE ~ NA_real_
  )) %>%
  select(Gene, Binarized)

count(res_control_bin[!is.na(res_control_bin$Binarized), ])
head(res_control_bin)

metadata_NORDIC_control <- data.frame(
  Gene = c("annotation", "perturbed", "perturbation", "cell_line", "sigid"),
  Control = c("2", "ALL", "mixed", "Pod_all", "Control_dataset"),
  stringsAsFactors = FALSE
)

control_export <- res_control_bin %>%
  mutate(Control = ifelse(is.na(Binarized), "", as.character(Binarized))) %>%
  select(Gene, Control)

control_with_metadata <- bind_rows(metadata_NORDIC_control, control_export)
colnames(control_with_metadata) <- c("", "Control")

write_csv(control_with_metadata, "../../models/podocyte/control_dataset.csv")

# -----------------------------------------------------------------------------
# 6. Merging the datasets into a NORDic experiments file
# -----------------------------------------------------------------------------
# Experiments included: PARCC (VASN KD), LATS2 OE, RARRES1 OE, GPR124 OE.
# Excluded: RARRES1 KD (vehicle and TNFa-treated arms).

# Build the NORDic metadata header rows for each experiment
# annotation: "2" = post-treatment profile; "1" = control profile
# perturbed/perturbation: "None" for the control column
metadata_rows <- data.frame(
  Gene = c("annotation", "perturbed", "perturbation", "cell_line", "sigid"),
  PARCC = c("2", "VASN", "KD", "Pod1", "NGS21-103"),
  LATS2 = c("2", "LATS2", "OE", "Pod2", "GSE114987"),
  RARRES1_OE = c("2", "RARRES1", "OE", "Pod3", "GSE151484"),
  GPR124_OE = c("2", "GPR124", "OE", "Pod4", "GSE280773"),
  Control = c("1", "None", "None", "Pod_all", "Control_dataset"),
  stringsAsFactors = FALSE
)

# Merge binarized results on Gene (full join to keep all genes)
merged_data <- res_PARCC %>%
  rename(PARCC = Binarized) %>%
  full_join(res_LATS2 %>% rename(LATS2 = Binarized), by = "Gene") %>%
  full_join(res_RARRES1_OE %>% rename(RARRES1_OE = Binarized), by = "Gene") %>%
  full_join(res_GPR124 %>% rename(GPR124_OE = Binarized), by = "Gene") %>%
  full_join(res_control_bin %>% rename(Control = Binarized), by = "Gene") %>%
  mutate(across(c(PARCC, LATS2, RARRES1_OE, GPR124_OE, Control), ~ ifelse(is.na(.), "", as.character(.))))

# Bind metadata header on top of gene data and set first column name to "" (NORDic format)
experiments_nordic <- bind_rows(metadata_rows, merged_data)
colnames(experiments_nordic)[1] <- ""

print(head(experiments_nordic, 10))

# Export as CSV - NORDic reads experiments_fname with sep="," and converts "" to NaN
write_csv(
  experiments_nordic,
  "../../models/podocyte/experiments_DESeq2.csv"
)

# Helper to convert normalized matrices into data frames keyed by Gene
norm_counts_to_df <- function(norm_mat) {
  norm_mat %>%
    as.data.frame() %>%
    rownames_to_column("Gene")
}

norm_counts_tables <- list(
  norm_counts_PARCC = norm_counts_to_df(norm_counts_PARCC),
  norm_counts_LATS2 = norm_counts_to_df(norm_counts_LATS2),
  norm_counts_RARRES1_OE = norm_counts_to_df(norm_counts_RARRES1_OE),
  norm_counts_GPR124 = norm_counts_to_df(norm_counts_GPR124)
)

column_order_raw <- norm_counts_tables %>%
  lapply(function(tbl) setdiff(colnames(tbl), "Gene")) %>%
  unlist(use.names = FALSE) %>%
  unique()

norm_counts_joined <- reduce(norm_counts_tables, full_join, by = "Gene") %>%
  mutate(Gene = make.unique(Gene)) %>%
  select(Gene, all_of(column_order_raw)) %>%
  mutate(across(-Gene, as.character))

# Build per-sample metadata rows using PEPR-derived metadata tables
sample_metadata_LATS2 <- metadata_LATS2 %>%
  rownames_to_column("sample") %>%
  mutate(
    annotation_val = if_else(condition == "Control", "1", "2"),
    perturbed_val = if_else(condition == "Control", "None", "LATS2"),
    perturbation_val = if_else(condition == "Control", "None", "OE"),
    cell_line = "Pod2",
    sigid = sample
  ) %>%
  select(sample, annotation_val, perturbed_val, perturbation_val, cell_line, sigid)

sample_metadata_RARRES1_OE <- metadata_RARRES1_OE %>%
  rownames_to_column("sample") %>%
  mutate(
    annotation_val = if_else(condition == "Control", "1", "2"),
    perturbed_val = if_else(condition == "Control", "None", "RARRES1"),
    perturbation_val = if_else(condition == "Control", "None", "OE"),
    cell_line = "Pod3",
    sigid = sample
  ) %>%
  select(sample, annotation_val, perturbed_val, perturbation_val, cell_line, sigid)

sample_metadata_GPR124 <- metadata_GPR124 %>%
  rownames_to_column("sample") %>%
  mutate(
    annotation_val = if_else(condition == "Control", "1", "2"),
    perturbed_val = if_else(condition == "Control", "None", "GPR124"),
    perturbation_val = if_else(condition == "Control", "None", "OE"),
    cell_line = "Pod4",
    sigid = sample
  ) %>%
  select(sample, annotation_val, perturbed_val, perturbation_val, cell_line, sigid)

sample_metadata <- bind_rows(
  metadata_PARCC %>%
    rownames_to_column("sample") %>%
    mutate(
      annotation_val = if_else(condition == "Control", "1", "2"),
      perturbed_val = if_else(condition == "Control", "None", "VASN"),
      perturbation_val = if_else(condition == "Control", "None", "KD"),
      cell_line = "Pod1",
      sigid = sample
    ) %>%
    select(sample, annotation_val, perturbed_val, perturbation_val, cell_line, sigid),
  sample_metadata_LATS2,
  sample_metadata_RARRES1_OE,
  sample_metadata_GPR124
) %>%
  mutate(sample = as.character(sample))

# Keep only expected sample columns in the final normalized matrix
column_order <- column_order_raw[column_order_raw %in% sample_metadata$sample]

sample_metadata <- sample_metadata %>%
  mutate(sample = factor(sample, levels = column_order)) %>%
  arrange(sample)

norm_counts_joined <- norm_counts_joined %>%
  select(Gene, any_of(column_order))

metadata_matrix <- rbind(
  annotation = sample_metadata$annotation_val,
  perturbed = sample_metadata$perturbed_val,
  perturbation = sample_metadata$perturbation_val,
  cell_line = sample_metadata$cell_line,
  sigid = sample_metadata$sigid
)
colnames(metadata_matrix) <- as.character(sample_metadata$sample)

metadata_rows_norm <- tibble(
  Gene = rownames(metadata_matrix)
) %>%
  bind_cols(as.data.frame(metadata_matrix, stringsAsFactors = FALSE))

experiments_nordic_norm <- bind_rows(metadata_rows_norm, norm_counts_joined)
colnames(experiments_nordic_norm)[1] <- ""

write_csv(
  experiments_nordic_norm,
  "../../models/podocyte/experiments_normalized_counts.csv"
)

# -----------------------------------------------------------------------------
# 7. DEG Summary Statistics
# -----------------------------------------------------------------------------

# Collect all binarized results into a named list
deg_results <- list(
  PARCC      = res_PARCC,
  LATS2      = res_LATS2,
  RARRES1_OE = res_RARRES1_OE,
  GPR124_OE  = res_GPR124,
  Control    = res_control_bin
)

# Compute per-experiment statistics
deg_stats <- bind_rows(lapply(names(deg_results), function(exp) {
  df <- deg_results[[exp]]
  n_up <- sum(df$Binarized == 1, na.rm = TRUE)
  n_down <- sum(df$Binarized == 0, na.rm = TRUE)
  tibble(
    experiment     = exp,
    total_genes    = nrow(df),
    n_up           = n_up,
    n_down         = n_down,
    n_deg          = n_up + n_down,
    n_undetermined = nrow(df) - (n_up + n_down),
    pct_deg        = round(100 * (n_up + n_down) / nrow(df), 2)
  )
}))

print(deg_stats)

write_csv(deg_stats, "../../models/podocyte/deg_summary_stats.csv")
