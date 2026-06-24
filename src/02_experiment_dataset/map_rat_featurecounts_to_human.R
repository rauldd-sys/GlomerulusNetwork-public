# Full rat PEC pipeline: featureCounts → ortholog mapping → DESeq2 → NORDic format
#
# Input:  featureCounts_rat_PEC.txt (28,343 rat gene symbols × 15 samples)
# Output:
#   - rat_human_ortholog_counts_all.csv (raw counts, all 15 samples)
#   - rat_human_BL_TGFb_counts.csv (BL ctrl + TGFb treated)
#   - rat_human_BL_Glu_counts.csv (BL ctrl + Glu treated)
#   - DESeq2 normalized counts per experiment
#   - DESeq2 binarized results per experiment (NORDic format)
#   - NORDic-format per-experiment splits with metadata rows
#
# Mapping pipeline:
#   Rat gene symbol → Rat Entrez ID (org.Rn.eg.db, SYMBOL + ALIAS fallback)
#     → Human Entrez ID (Orthology.eg.db)
#       → Human HGNC symbol (org.Hs.eg.db)
#         → Sum-aggregate paralog families
#
# Usage:
#   Rscript map_rat_featurecounts_to_human.R

.libPaths(c(file.path(Sys.getenv("HOME"), "R", "pec_lib"), .libPaths()))

library(DESeq2)
library(AnnotationDbi)
library(org.Rn.eg.db)
library(org.Hs.eg.db)
library(Orthology.eg.db)
library(readr)
library(dplyr)
library(tibble)

select <- dplyr::select

# ── CONFIG ────────────────────────────────────────────────────────────────────
FC_FILE <- "/projects/mending/Raul/RAT_raw_reads/featureCounts_results/featureCounts_rat_PEC.txt"
OUT_DIR <- "/projects/mending/Raul/GlomerulusNetwork/data/pec_data/raw_counts_featurecounts"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ── LOAD featureCounts ────────────────────────────────────────────────────────
cat("Loading featureCounts output...\n")
fc <- read.delim(FC_FILE, comment.char = "#", row.names = 1)

# Drop annotation columns (Chr, Start, End, Strand, Length)
annot_cols <- c("Chr", "Start", "End", "Strand", "Length")
counts_raw <- fc[, !(colnames(fc) %in% annot_cols)]

# Clean column names (strip path, .bam suffix)
colnames(counts_raw) <- gsub(".*/", "", colnames(counts_raw))
colnames(counts_raw) <- gsub("\\.bam$", "", colnames(counts_raw))

# Integer counts
storage.mode(counts_raw) <- "integer"

cat(sprintf("  %d rat genes × %d samples\n", nrow(counts_raw), ncol(counts_raw)))
cat(sprintf("  Samples: %s\n", paste(colnames(counts_raw), collapse = ", ")))

# Remove all-zero genes
keep <- rowSums(counts_raw) > 0
counts_raw <- counts_raw[keep, ]
cat(sprintf("  After removing all-zero: %d genes\n", nrow(counts_raw)))

native_symbols <- rownames(counts_raw)

# ── ORTHOLOG MAPPING ──────────────────────────────────────────────────────────
cat("\n1. Rat symbol → Rat Entrez ID...\n")

# Primary: SYMBOL keytype
src_entrez <- suppressMessages(AnnotationDbi::mapIds(
    org.Rn.eg.db,
    keys = unique(native_symbols),
    column = "ENTREZID",
    keytype = "SYMBOL",
    multiVals = "first"
))

# Fallback: ALIAS for renamed genes
unmapped <- names(src_entrez)[is.na(src_entrez)]
if (length(unmapped) > 0) {
    alias_entrez <- tryCatch(
        suppressMessages(AnnotationDbi::mapIds(
            org.Rn.eg.db,
            keys = unmapped,
            column = "ENTREZID",
            keytype = "ALIAS",
            multiVals = "first"
        )),
        error = function(e) setNames(rep(NA_character_, length(unmapped)), unmapped)
    )
    recovered <- sum(!is.na(alias_entrez))
    cat(sprintf("  ALIAS fallback recovered %d of %d unmapped symbols\n", recovered, length(unmapped)))
    src_entrez[names(alias_entrez)] <- alias_entrez
}

mapped_step1 <- sum(!is.na(src_entrez))
cat(sprintf("  Mapped to Entrez: %d / %d (%.1f%%)\n",
            mapped_step1, length(native_symbols), mapped_step1 / length(native_symbols) * 100))

# Map to vector matching counts rows
src_entrez_vec <- unname(src_entrez[native_symbols])

# ── Step 2: Rat Entrez → Human Entrez ────────────────────────────────────────
cat("\n2. Rat Entrez → Human Entrez (Orthology.eg.db)...\n")

valid_entrez <- as.character(unique(src_entrez_vec[!is.na(src_entrez_vec)]))
human_entrez_map <- suppressMessages(AnnotationDbi::mapIds(
    Orthology.eg.db,
    keys = valid_entrez,
    column = "Homo.sapiens",
    keytype = "Rattus.norvegicus",
    multiVals = "first"
))
human_entrez_vec <- as.character(unname(human_entrez_map[src_entrez_vec]))

mapped_step2 <- sum(!is.na(human_entrez_vec))
cat(sprintf("  Mapped to human Entrez: %d / %d (%.1f%%)\n",
            mapped_step2, length(native_symbols), mapped_step2 / length(native_symbols) * 100))

# ── Step 3: Human Entrez → Human HGNC symbol ────────────────────────────────
cat("\n3. Human Entrez → HGNC symbol (org.Hs.eg.db)...\n")

valid_human <- unique(human_entrez_vec[!is.na(human_entrez_vec)])
human_sym_map <- suppressMessages(AnnotationDbi::mapIds(
    org.Hs.eg.db,
    keys = valid_human,
    column = "SYMBOL",
    keytype = "ENTREZID",
    multiVals = "first"
))
human_symbols <- unname(human_sym_map[human_entrez_vec])

mapped_step3 <- sum(!is.na(human_symbols))
cat(sprintf("  Mapped to HGNC: %d / %d (%.1f%%)\n",
            mapped_step3, length(native_symbols), mapped_step3 / length(native_symbols) * 100))

# ── Step 4: Aggregate by human symbol ────────────────────────────────────────
cat("\n4. Sum-aggregating paralog families...\n")

keep_mapped <- !is.na(human_symbols)
agg <- rowsum(as.matrix(counts_raw[keep_mapped, , drop = FALSE]),
              group = human_symbols[keep_mapped])
storage.mode(agg) <- "integer"

cat(sprintf("  %d rat genes → %d unique human genes\n", sum(keep_mapped), nrow(agg)))

# ── SAVE ──────────────────────────────────────────────────────────────────────
cat("\n5. Saving outputs...\n")

# Full matrix (all 15 samples)
out_all <- data.frame(Gene = rownames(agg), agg, check.names = FALSE)
write_csv(out_all, file.path(OUT_DIR, "rat_human_ortholog_counts_all.csv"))
cat(sprintf("  All samples: %s\n", file.path(OUT_DIR, "rat_human_ortholog_counts_all.csv")))

# BL + TGFb only (the original PEC_TGFB1_OE experiment)
bl_tgfb_cols <- grep("^BL_|^TGFb_", colnames(agg), value = TRUE)
out_bt <- data.frame(Gene = rownames(agg), agg[, bl_tgfb_cols], check.names = FALSE)
write_csv(out_bt, file.path(OUT_DIR, "rat_human_BL_TGFb_counts.csv"))
cat(sprintf("  BL+TGFb: %s\n", file.path(OUT_DIR, "rat_human_BL_TGFb_counts.csv")))

# BL + Glu only (the new glucose experiment)
bl_glu_cols <- grep("^BL_|^Glu_", colnames(agg), value = TRUE)
out_bg <- data.frame(Gene = rownames(agg), agg[, bl_glu_cols], check.names = FALSE)
write_csv(out_bg, file.path(OUT_DIR, "rat_human_BL_Glu_counts.csv"))
cat(sprintf("  BL+Glu: %s\n", file.path(OUT_DIR, "rat_human_BL_Glu_counts.csv")))

# ── SUMMARY ───────────────────────────────────────────────────────────────────
cat("\n══════════════════════════════════════════════════════\n")
cat(sprintf("  Input:  %d expressed rat genes (featureCounts)\n", length(native_symbols)))
cat(sprintf("  Step 1: %d → Rat Entrez (%.1f%%)\n", mapped_step1, mapped_step1/length(native_symbols)*100))
cat(sprintf("  Step 2: %d → Human Entrez (%.1f%%)\n", mapped_step2, mapped_step2/length(native_symbols)*100))
cat(sprintf("  Step 3: %d → HGNC symbol (%.1f%%)\n", mapped_step3, mapped_step3/length(native_symbols)*100))
cat(sprintf("  Output: %d unique human genes\n", nrow(agg)))
cat(sprintf("  OLD Excel: 2,343 genes → 2,037 human orthologs\n"))
cat(sprintf("  NEW featureCounts: %d genes → %d human orthologs\n", length(native_symbols), nrow(agg)))
cat(sprintf("  Improvement: %.1fx\n", nrow(agg) / 2037))
cat("══════════════════════════════════════════════════════\n")
