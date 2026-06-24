.libPaths(c(file.path(Sys.getenv("HOME"), "R", "pec_lib"), .libPaths()))

library(DESeq2)
library(tximport)
library(ggplot2)
library(AnnotationDbi)
library(org.Mm.eg.db)
library(org.Rn.eg.db)
library(Orthology.eg.db)
library(org.Hs.eg.db)
library(tibble)
library(readr)
library(readxl)
library(dplyr)

# Resolve masking from AnnotationDbi / S4Vectors (they export select/rename too)
select <- dplyr::select
rename <- dplyr::rename
count <- dplyr::count

# ──────────────────────────────────────────────────────────────────────────────
# CONFIG
# ──────────────────────────────────────────────────────────────────────────────

# DATA_ROOT <- "/Users/raulduran/Documents/M2_GENIOMHE/stage_IBENS/GlomerulusNetwork/data"  # Mac
DATA_ROOT <- "/projects/mending/Raul/GlomerulusNetwork/data"  # Cluster
PEC_OUT_DIR <- file.path(DATA_ROOT, "PEC")
NORM_OUT_DIR <- file.path(PEC_OUT_DIR, "DESeq2_normalized_counts")

PADJ_CUTOFF <- 0.05
LFC_CUTOFF <- 1.5

# When FALSE, skip the native-symbol DESeq runs and don't re-write the
# native CSVs (they already exist from prior runs). The human-ortholog
# runs and the combined PEC baseline still execute — they only need the
# loaded counts and resolved symbols, not the native DESeq fit.
RERUN_NATIVE_DESEQ <- FALSE

# ──────────────────────────────────────────────────────────────────────────────
# HELPERS
# ──────────────────────────────────────────────────────────────────────────────

# Resolve Ensembl IDs to gene symbols using an OrgDb, with Excel-provided map
# as the primary source and OrgDb as the fallback.
resolve_symbols <- function(ensembl_ids, excel_map, excel_sym_col, orgdb) {
    excel_sym <- excel_map[[excel_sym_col]][match(ensembl_ids, excel_map$ensembl_gene_id)]
    excel_sym[excel_sym == ""] <- NA_character_

    need_lookup <- ensembl_ids[is.na(excel_sym)]
    orgdb_sym <- rep(NA_character_, length(ensembl_ids))
    if (length(need_lookup) > 0) {
        looked_up <- suppressMessages(AnnotationDbi::mapIds(
            orgdb,
            keys = unique(need_lookup), column = "SYMBOL",
            keytype = "ENSEMBL", multiVals = "first"
        ))
        orgdb_sym[is.na(excel_sym)] <- looked_up[need_lookup]
    }

    coalesce(excel_sym, orgdb_sym)
}

# Binarize DESeq results: 1 (up), 0 (down), NA (not significant).
# CSV write step converts NA -> "" downstream, matching NORDic convention.
binarize_lfc <- function(df,
                         padj_col    = "padj",
                         lfc_col     = "log2FoldChange",
                         padj_cutoff = PADJ_CUTOFF,
                         lfc_cutoff  = LFC_CUTOFF) {
    padj <- df[[padj_col]]
    lfc  <- df[[lfc_col]]
    out  <- rep(NA_real_, nrow(df))
    sig  <- !is.na(padj) & !is.na(lfc) & padj < padj_cutoff
    out[sig & lfc >  lfc_cutoff] <- 1
    out[sig & lfc < -lfc_cutoff] <- 0
    out
}

# Sanity check
local({
    test_df <- data.frame(
        padj           = c(0.01, 0.01, 0.01, 0.50, NA_real_),
        log2FoldChange = c(2.0, -2.0, 0.5, 2.0, 2.0)
    )
    expected <- c(1, 0, NA, NA, NA)
    actual <- binarize_lfc(test_df)
    stopifnot(identical(as.numeric(actual), as.numeric(expected)))
})

# Sum aggregation can inflate counts for genes with large paralog families
# (e.g. olfactory receptors, histone clusters). DESeq's size-factor
# normalisation corrects per-sample depth but not per-gene aggregation bias.
# Acceptable for PEC analysis where paralog-heavy genes are unlikely drivers.
aggregate_counts_to_human <- function(counts_matrix, native_symbols, from_org) {
    # 1. Native symbol → source Entrez ID (SYMBOL first, ALIAS fallback)
    unique_syms <- unique(native_symbols[!is.na(native_symbols)])
    src_entrez <- suppressMessages(AnnotationDbi::mapIds(
        from_org,
        keys = unique_syms,
        column = "ENTREZID",
        keytype = "SYMBOL",
        multiVals = "first"
    ))

    # Fallback: try ALIAS for symbols that failed SYMBOL lookup
    # (catches renamed genes like Ctgf→Ccn2, Fam214b→Washc4, etc.)
    unmapped_syms <- names(src_entrez)[is.na(src_entrez)]
    if (length(unmapped_syms) > 0) {
        alias_entrez <- tryCatch(
            suppressMessages(AnnotationDbi::mapIds(
                from_org,
                keys = unmapped_syms,
                column = "ENTREZID",
                keytype = "ALIAS",
                multiVals = "first"
            )),
            error = function(e) setNames(rep(NA_character_, length(unmapped_syms)), unmapped_syms)
        )
        recovered <- sum(!is.na(alias_entrez))
        if (recovered > 0) {
            cat("  ALIAS fallback recovered", recovered, "of", length(unmapped_syms), "unmapped symbols\n")
            src_entrez[names(alias_entrez)] <- alias_entrez
        }
    }
    src_entrez_vec <- unname(src_entrez[native_symbols])

    # 2. Source Entrez → human Entrez via Orthology.eg.db
    valid_entrez <- as.character(unique(src_entrez_vec[!is.na(src_entrez_vec)]))
    # Determine the correct column for this organism
    from_col <- if (identical(from_org, org.Mm.eg.db)) {
        "Mus.musculus"
    } else if (identical(from_org, org.Rn.eg.db)) {
        "Rattus.norvegicus"
    } else {
        stop("Unsupported organism database")
    }
    human_entrez_map <- suppressMessages(AnnotationDbi::mapIds(
        Orthology.eg.db,
        keys = valid_entrez,
        column = "Homo.sapiens",
        keytype = from_col,
        multiVals = "first"
    ))
    # Coerce to character — Orthology.eg.db returns integer Entrez IDs,
    # but named-vector indexing requires character keys to do name-based
    # (not positional) lookup.
    human_entrez_vec <- as.character(unname(human_entrez_map[src_entrez_vec]))

    # 3. Human Entrez → human symbol
    valid_human <- unique(human_entrez_vec[!is.na(human_entrez_vec)])
    human_sym_map <- suppressMessages(AnnotationDbi::mapIds(
        org.Hs.eg.db,
        keys = valid_human,
        column = "SYMBOL",
        keytype = "ENTREZID",
        multiVals = "first"
    ))
    human_symbols <- unname(human_sym_map[human_entrez_vec])

    # 4. Drop rows with NA at any mapping step
    keep <- !is.na(human_symbols)
    cat("Aggregation:", sum(!is.na(native_symbols)), "source rows →")

    # 5. Aggregate by sum: multiple source rows → same human symbol
    agg <- rowsum(counts_matrix[keep, , drop = FALSE], group = human_symbols[keep])
    storage.mode(agg) <- "integer"

    cat("", nrow(agg), "human gene rows\n")
    agg
}

# Species-specific count loader, returning a uniform structure.
build_native_inputs <- function(species) {
    if (species == "mouse") {
        # Import Excel annotation map
        excel <- read_xlsx(file.path(
            DATA_ROOT, "PARCC",
            "A_NGS23-014_Mouse_PEC_HB-EGF_vs_CT.xlsx"
        ))
        annotation_map <- excel %>%
            select(ensembl_gene_id, mgi_symbol)

        # Load RSEM expected counts via tximport
        rsem_dir <- file.path(
            DATA_ROOT, "PARCC",
            "raw/Donnees_RSEM_brutes NGS23-014_Mouse_PEC"
        )
        rsem_files <- c(
            DMSO_1 = file.path(rsem_dir, "DMSO1_S1.resultsRSEM.genes.results"),
            DMSO_2 = file.path(rsem_dir, "DMSO2_S2.resultsRSEM.genes.results"),
            DMSO_3 = file.path(rsem_dir, "DMSO3_S3.resultsRSEM.genes.results"),
            EGFR_1 = file.path(rsem_dir, "HB-EGF1_S4.resultsRSEM.genes.results"),
            EGFR_2 = file.path(rsem_dir, "HB-EGF2_S5.resultsRSEM.genes.results"),
            EGFR_3 = file.path(rsem_dir, "HB-EGF3_S6.resultsRSEM.genes.results")
        )
        txi <- tximport(rsem_files, type = "rsem", txIn = FALSE, txOut = FALSE)

        # Remove genes with zero effective length
        keep <- apply(txi$length, 1, function(row) all(row > 0))
        txi$abundance <- txi$abundance[keep, ]
        txi$counts <- txi$counts[keep, ]
        txi$length <- txi$length[keep, ]

        counts_native <- round(txi$counts)
        storage.mode(counts_native) <- "integer"

        metadata <- data.frame(
            condition = factor(c(rep("Control", 3), rep("EGFR_OE", 3)),
                levels = c("Control", "EGFR_OE")
            ),
            row.names = colnames(counts_native)
        )

        native_symbols <- resolve_symbols(
            rownames(counts_native), annotation_map, "mgi_symbol", org.Mm.eg.db
        )

        list(
            counts_native  = counts_native,
            txi            = txi,
            annotation_map = annotation_map,
            native_symbols = native_symbols,
            metadata       = metadata,
            sym_col        = "mgi_symbol",
            orgdb          = org.Mm.eg.db
        )
    } else if (species == "rat") {
        # OLD: pre-filtered Excel with only 2,343 genes
        # excel <- read_xlsx(file.path(
        #     DATA_ROOT, "PARCC",
        #     "A_Rat_PEC_TGF_vs_CT_.xlsx"
        # ))

        # NEW: featureCounts on full BAMs (28,343 genes, 19,691 expressed)
        fc_raw <- read.delim(file.path(
            "/projects/mending/Raul/RAT_raw_reads/featureCounts_results",
            "featureCounts_rat_PEC.txt"
        ), comment.char = "#", check.names = FALSE)
        # First column = Geneid (gene symbols)
        gene_ids <- fc_raw[[1]]
        # Drop Geneid + annotation columns
        fc_raw <- fc_raw[, !(colnames(fc_raw) %in% c("Geneid", "Chr", "Start", "End", "Strand", "Length"))]
        # Column names are full paths: /projects/.../BL_48_1.bam → BL_48_1_count
        colnames(fc_raw) <- paste0(sub("\\.bam$", "", basename(colnames(fc_raw))), "_count")
        rownames(fc_raw) <- gene_ids
        cat("  featureCounts columns:", paste(head(colnames(fc_raw), 6), collapse=", "), "\n")
        cat("  Genes:", nrow(fc_raw), "\n")

        annotation_map <- data.frame(
            ensembl_gene_id = gene_ids,
            gene_name = gene_ids,
            stringsAsFactors = FALSE
        )

        count_cols <- c(
            "BL_48_1_count", "BL_48_3_count", "BL_48_4_count",
            "BL_48_5_count", "BL_48_6_count",
            "TGFb_48_1_count", "TGFb_48_3_count", "TGFb_48_4_count",
            "TGFb_48_5_count", "TGFb_48_6_count"
        )
        counts_native <- as.matrix(fc_raw[, count_cols])
        storage.mode(counts_native) <- "integer"
        counts_native <- counts_native[
            complete.cases(counts_native) & rowSums(counts_native) > 0,
        ]

        metadata <- data.frame(
            condition = factor(c(rep("Control", 5), rep("TGFB1_OE", 5)),
                levels = c("Control", "TGFB1_OE")
            ),
            row.names = colnames(counts_native)
        )

        native_symbols <- resolve_symbols(
            rownames(counts_native), annotation_map, "gene_name", org.Rn.eg.db
        )

        list(
            counts_native  = counts_native,
            txi            = NULL,
            annotation_map = annotation_map,
            native_symbols = native_symbols,
            metadata       = metadata,
            sym_col        = "gene_name",
            orgdb          = org.Rn.eg.db
        )
    } else {
        stop("Unknown species: ", species)
    }
}

# Generic DESeq runner + NORDic export.
run_deseq_and_export <- function(counts, metadata, design, gene_ids,
                                 nordic_meta, out_norm_csv, out_binar_csv,
                                 txi = NULL, sample_label_col = NULL) {
    # Determine the NORDic column name from nordic_meta
    label_col <- if (!is.null(sample_label_col)) {
        sample_label_col
    } else {
        setdiff(colnames(nordic_meta), "Gene")
    }

    # Build DESeq dataset — use tximport path when available (mouse native)
    if (!is.null(txi)) {
        dds <- DESeqDataSetFromTximport(txi, colData = metadata, design = design)
    } else {
        dds <- DESeqDataSetFromMatrix(
            countData = counts, colData = metadata,
            design = design
        )
    }

    dds <- DESeq(dds)
    res <- results(dds)
    res <- res[order(res$padj), ]

    # Normalised counts with gene symbols
    norm_counts <- counts(dds, normalized = TRUE) %>%
        as.data.frame() %>%
        rownames_to_column("row_id")

    norm_counts <- norm_counts %>%
        mutate(Gene = make.unique(coalesce(
            gene_ids[match(row_id, rownames(counts))],
            row_id
        ))) %>%
        select(Gene, everything(), -row_id) %>%
        column_to_rownames("Gene")

    write_csv(
        norm_counts %>% rownames_to_column("Gene"),
        out_norm_csv
    )

    # Full results with gene symbols
    res_full <- as.data.frame(res) %>%
        rownames_to_column("row_id") %>%
        mutate(Gene = coalesce(
            gene_ids[match(row_id, rownames(counts))],
            row_id
        ))

    # Binarize for NORDic export
    res_full$Binarized <- binarize_lfc(res_full)

    binar_export <- res_full %>%
        mutate(!!label_col := ifelse(is.na(Binarized), "", as.character(Binarized))) %>%
        select(Gene, all_of(label_col))

    export <- bind_rows(nordic_meta, binar_export)
    write_csv(export, out_binar_csv)

    # Full DESeq2 results table (baseMean, log2FC, padj, etc.)
    out_full_csv <- gsub("_binarized", "_full_results", out_binar_csv)
    write_csv(res_full %>% select(Gene, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj, Binarized),
              out_full_csv)

    cat("Wrote:", out_norm_csv, "\n")
    cat("Wrote:", out_binar_csv, "\n")
    cat("Wrote:", out_full_csv, "\n")
    cat("Non-NA binarized genes:", sum(!is.na(res_full$Binarized)), "\n\n")

    list(res_full = res_full, norm_counts = norm_counts)
}

# ──────────────────────────────────────────────────────────────────────────────
# RUN: MOUSE (HB-EGF OE)
# ──────────────────────────────────────────────────────────────────────────────

cat("══════════════════════════════════════════════════════════════\n")
cat("  Mouse PEC (HB-EGF OE)\n")
cat("══════════════════════════════════════════════════════════════\n\n")

mouse_inputs <- build_native_inputs("mouse")

mouse_nordic_meta <- data.frame(
    Gene = c("annotation", "perturbed", "perturbation", "cell_line", "sigid"),
    PEC_EGFR_OE = c("2", "EGFR", "OE", "PEC_Mouse", "NGS23-014"),
    stringsAsFactors = FALSE
)

# Native run (skipped if RERUN_NATIVE_DESEQ is FALSE)
if (RERUN_NATIVE_DESEQ) {
    cat("--- Native-symbol DESeq ---\n")
    mouse_native <- run_deseq_and_export(
        counts = mouse_inputs$counts_native,
        metadata = mouse_inputs$metadata,
        design = ~condition,
        gene_ids = mouse_inputs$native_symbols,
        txi = mouse_inputs$txi,
        nordic_meta = mouse_nordic_meta,
        out_norm_csv = file.path(NORM_OUT_DIR, "NGS23-014_PEC_normalized_counts.csv"),
        out_binar_csv = file.path(PEC_OUT_DIR, "PARCC_DESeq2_PEC_EGFR_OE_results_binarized.csv")
    )
}

# Human-aggregated run
cat("--- Human-ortholog DESeq ---\n")
mouse_human_counts <- aggregate_counts_to_human(
    counts_matrix  = mouse_inputs$counts_native,
    native_symbols = mouse_inputs$native_symbols,
    from_org       = org.Mm.eg.db
)
mouse_human <- run_deseq_and_export(
    counts = mouse_human_counts,
    metadata = mouse_inputs$metadata,
    design = ~condition,
    gene_ids = rownames(mouse_human_counts),
    nordic_meta = mouse_nordic_meta,
    out_norm_csv = file.path(NORM_OUT_DIR, "NGS23-014_PEC_normalized_counts_human.csv"),
    out_binar_csv = file.path(PEC_OUT_DIR, "PARCC_DESeq2_PEC_EGFR_OE_results_binarized_human.csv")
)

# ──────────────────────────────────────────────────────────────────────────────
# RUN: RAT (TGFB1 OE)
# ──────────────────────────────────────────────────────────────────────────────

cat("══════════════════════════════════════════════════════════════\n")
cat("  Rat PEC (TGFB1 OE)\n")
cat("══════════════════════════════════════════════════════════════\n\n")

rat_inputs <- build_native_inputs("rat")

rat_nordic_meta <- data.frame(
    Gene = c("annotation", "perturbed", "perturbation", "cell_line", "sigid"),
    PEC_TGFB1_OE = c("2", "TGFB1", "OE", "PEC_Rat", "Rat_TGFB1"),
    stringsAsFactors = FALSE
)

# Native run (skipped if RERUN_NATIVE_DESEQ is FALSE)
if (RERUN_NATIVE_DESEQ) {
    cat("--- Native-symbol DESeq ---\n")
    rat_native <- run_deseq_and_export(
        counts = rat_inputs$counts_native,
        metadata = rat_inputs$metadata,
        design = ~condition,
        gene_ids = rat_inputs$native_symbols,
        nordic_meta = rat_nordic_meta,
        out_norm_csv = file.path(NORM_OUT_DIR, "Rat_PEC_TGFB1_normalized_counts.csv"),
        out_binar_csv = file.path(PEC_OUT_DIR, "PARCC_DESeq2_PEC_TGFB1_OE_results_binarized.csv")
    )
}

# Human-aggregated run
cat("--- Human-ortholog DESeq ---\n")
rat_human_counts <- aggregate_counts_to_human(
    counts_matrix  = rat_inputs$counts_native,
    native_symbols = rat_inputs$native_symbols,
    from_org       = org.Rn.eg.db
)
# Save raw human-ortholog counts (pre-DESeq2, for NORDic binarization pipeline)
write_csv(
    as.data.frame(rat_human_counts) %>% rownames_to_column("Gene"),
    file.path(NORM_OUT_DIR, "Rat_PEC_TGFB1_raw_human_counts.csv")
)
cat("Wrote raw human-ortholog counts:", nrow(rat_human_counts), "genes\n")

rat_human <- run_deseq_and_export(
    counts = rat_human_counts,
    metadata = rat_inputs$metadata,
    design = ~condition,
    gene_ids = rownames(rat_human_counts),
    nordic_meta = rat_nordic_meta,
    out_norm_csv = file.path(NORM_OUT_DIR, "Rat_PEC_TGFB1_normalized_counts_human.csv"),
    out_binar_csv = file.path(PEC_OUT_DIR, "PARCC_DESeq2_PEC_TGFB1_OE_results_binarized_human.csv")
)

# ──────────────────────────────────────────────────────────────────────────────
# RUN: COMBINED PEC BASELINE
# ──────────────────────────────────────────────────────────────────────────────

cat("══════════════════════════════════════════════════════════════\n")
cat("  Combined PEC baseline (mouse + rat, human-ortholog space)\n")
cat("══════════════════════════════════════════════════════════════\n\n")

# Inner join on human symbol — keep only genes present in both species
common_human <- intersect(rownames(mouse_human_counts), rownames(rat_human_counts))
cat("Common human orthologs:", length(common_human), "\n")

combined_counts <- cbind(
    mouse_human_counts[common_human, ],
    rat_human_counts[common_human, ]
)

raw_conditions <- c(
    as.character(mouse_inputs$metadata$condition),
    as.character(rat_inputs$metadata$condition)
)
combined_metadata <- data.frame(
    species = factor(c(
        rep("Mouse", ncol(mouse_human_counts)),
        rep("Rat", ncol(rat_human_counts))
    )),
    condition = factor(
        ifelse(raw_conditions == "Control", "Control", "Perturbed"),
        levels = c("Control", "Perturbed")
    ),
    row.names = colnames(combined_counts)
)

combined_nordic_meta <- data.frame(
    Gene = c("annotation", "perturbed", "perturbation", "cell_line", "sigid"),
    PEC_baseline = c("1", "None", "None", "PEC", "PEC_baseline"),
    stringsAsFactors = FALSE
)

combined <- run_deseq_and_export(
    counts        = combined_counts,
    metadata      = combined_metadata,
    design        = ~ species + condition,
    gene_ids      = rownames(combined_counts),
    nordic_meta   = combined_nordic_meta,
    out_norm_csv  = file.path(NORM_OUT_DIR, "combined_human_baseline_normalized_counts.csv"),
    out_binar_csv = file.path(PEC_OUT_DIR, "PARCC_DESeq2_PEC_baseline_binarized.csv")
)

cat("Done.\n")
