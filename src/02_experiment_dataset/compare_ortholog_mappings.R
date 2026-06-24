# ══════════════════════════════════════════════════════════════════════════════
# Ortholog-mapping method comparison — HOST arm (R 4.1, host libs)
#
# Compares the CURRENT pipeline mapping against biomaRt, on the exact PEC
# mouse (HB-EGF OE) and rat (TGFB1 OE) native inputs, and emits a per-step
# attrition table combining both species.
#
#   CURRENT method (org.* + Orthology.eg.db, NCBI orthology):
#     native symbol → source Entrez (org.Mm/Rn.eg.db, SYMBOL + ALIAS fallback)
#       → human Entrez (Orthology.eg.db)
#         → human HGNC symbol (org.Hs.eg.db)
#           → unique human genes (sum-aggregate paralog families)
#
#   biomaRt method (Ensembl homology):
#     native gene → human ortholog symbol via the species mart's
#     hsapiens_homolog_associated_gene_name attribute → unique human genes
#
# The orthogene arm (Bioc >= 3.14, needs R 4.5) lives in the companion script
# compare_ortholog_orthogene.R and is run inside the bioc_R45.sif container.
# compare_ortholog_merge.R joins all three into the final comparison.
#
# Usage:  Rscript compare_ortholog_mappings.R
# ══════════════════════════════════════════════════════════════════════════════

.libPaths(c(file.path(Sys.getenv("HOME"), "R", "pec_lib"), .libPaths()))

suppressMessages({
    library(AnnotationDbi)
    library(org.Mm.eg.db)
    library(org.Rn.eg.db)
    library(Orthology.eg.db)
    library(org.Hs.eg.db)
    library(readxl)
    library(readr)
    library(dplyr)
})
select <- dplyr::select

# ── CONFIG ─────────────────────────────────────────────────────────────────────
DATA_ROOT <- "/projects/mending/Raul/GlomerulusNetwork/data"
OUT_DIR   <- file.path(DATA_ROOT, "pec_data", "ortholog_comparison")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

MOUSE_XLSX <- file.path(DATA_ROOT, "pec_data", "raw",
                        "A_NGS23-014_Mouse_PEC_HB-EGF_vs_CT.xlsx")
# Mouse native universe = RSEM gene_ids (the actual pipeline input). The live
# PARCC/raw symlink is dead; the RSEM files live in the archive.
MOUSE_RSEM_DIR <- file.path(DATA_ROOT,
    "../archive/_archive_data_old_layout/PARCC/raw/Donnees_RSEM_brutes NGS23-014_Mouse_PEC")
MOUSE_RSEM_SAMPLES <- c("DMSO1_S1", "DMSO2_S2", "DMSO3_S3",   # PEC_EGFR_OE samples
                        "HB-EGF1_S4", "HB-EGF2_S5", "HB-EGF3_S6")
RAT_FC     <- "/projects/mending/Raul/RAT_raw_reads/featureCounts_results/featureCounts_rat_PEC.txt"

# biomaRt + orthogene run in the R 4.5 container (compare_ortholog_orthogene.R):
# host biomaRt 2.48.3 / Bioc 3.13 is broken by the dbplyr>=2.4 lazy-collect bug,
# and orthogene needs Bioc>=3.14. This host arm does CURRENT + writes the shared
# native inputs the container methods consume.
RUN_BIOMART <- FALSE

# ── INPUTS ──────────────────────────────────────────────────────────────────────
# Mouse native universe: RSEM gene_ids, keeping genes with effective_length > 0 in
# every PEC sample (mirrors the tximport zero-length filter in exp_PEC_deseq.R).
# Symbols: Excel mgi_symbol primary, org.Mm ENSEMBL->SYMBOL fallback (= resolve_symbols).
load_mouse_native <- function() {
    files <- file.path(MOUSE_RSEM_DIR, paste0(MOUSE_RSEM_SAMPLES, ".resultsRSEM.genes.results"))
    stopifnot(all(file.exists(files)))
    first <- read.delim(files[1], stringsAsFactors = FALSE)
    gene_ids <- first$gene_id
    efflen <- sapply(files, function(f) read.delim(f, stringsAsFactors = FALSE)$effective_length)
    keep <- apply(efflen, 1, function(r) all(r > 0))
    ensembl <- gene_ids[keep]

    excel <- read_xlsx(MOUSE_XLSX)
    excel_sym <- as.character(excel$mgi_symbol)[match(ensembl, as.character(excel$ensembl_gene_id))]
    excel_sym[excel_sym == ""] <- NA_character_

    need <- ensembl[is.na(excel_sym)]
    fb <- rep(NA_character_, length(ensembl))
    if (length(need) > 0) {
        looked <- suppressMessages(AnnotationDbi::mapIds(
            org.Mm.eg.db, keys = unique(need),
            column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first"))
        fb[is.na(excel_sym)] <- looked[need]
    }
    data.frame(ensembl = ensembl,
               symbol  = dplyr::coalesce(excel_sym, fb),
               stringsAsFactors = FALSE)
}

# Rat native universe: featureCounts gene symbols, expressed (rowSums > 0).
load_rat_native <- function() {
    fc <- read.delim(RAT_FC, comment.char = "#", check.names = FALSE)
    gene_ids <- fc[[1]]
    cnt <- fc[, !(colnames(fc) %in% c("Geneid", "Chr", "Start", "End", "Strand", "Length")),
              drop = FALSE]
    cnt <- as.matrix(cnt)
    storage.mode(cnt) <- "double"
    expressed <- rowSums(cnt, na.rm = TRUE) > 0
    data.frame(
        ensembl = gene_ids,        # featureCounts has no Ensembl; symbol is the id
        symbol  = gene_ids,
        expressed = expressed,
        stringsAsFactors = FALSE
    )
}

# ── CURRENT METHOD (NCBI orthology via Entrez) ──────────────────────────────────
# Returns a per-input mapping table + per-step counts.
map_current <- function(native_symbols, from_org, from_col, label) {
    n_input <- length(native_symbols)
    uniq <- unique(native_symbols[!is.na(native_symbols)])

    # 1. native symbol -> source Entrez (SYMBOL, then ALIAS fallback)
    src <- suppressMessages(AnnotationDbi::mapIds(
        from_org, keys = uniq, column = "ENTREZID",
        keytype = "SYMBOL", multiVals = "first"))
    unmapped <- names(src)[is.na(src)]
    if (length(unmapped) > 0) {
        al <- tryCatch(suppressMessages(AnnotationDbi::mapIds(
            from_org, keys = unmapped, column = "ENTREZID",
            keytype = "ALIAS", multiVals = "first")),
            error = function(e) setNames(rep(NA_character_, length(unmapped)), unmapped))
        src[names(al)] <- al
    }
    src_vec <- unname(src[native_symbols])

    # 2. source Entrez -> human Entrez (Orthology.eg.db)
    valid_src <- as.character(unique(src_vec[!is.na(src_vec)]))
    he <- suppressMessages(AnnotationDbi::mapIds(
        Orthology.eg.db, keys = valid_src, column = "Homo.sapiens",
        keytype = from_col, multiVals = "first"))
    he_vec <- as.character(unname(he[src_vec]))

    # 3. human Entrez -> HGNC symbol (org.Hs.eg.db)
    valid_he <- unique(he_vec[!is.na(he_vec)])
    hs <- suppressMessages(AnnotationDbi::mapIds(
        org.Hs.eg.db, keys = valid_he, column = "SYMBOL",
        keytype = "ENTREZID", multiVals = "first"))
    hsym <- unname(hs[he_vec])

    steps <- c(
        input_native    = n_input,
        has_src_entrez  = sum(!is.na(src_vec)),
        has_human_entrez= sum(!is.na(he_vec)),
        has_hgnc        = sum(!is.na(hsym)),
        unique_human    = length(unique(hsym[!is.na(hsym)]))
    )
    map_df <- data.frame(
        species = label,
        native  = native_symbols,
        src_entrez   = src_vec,
        human_entrez = he_vec,
        human_symbol = hsym,
        stringsAsFactors = FALSE
    )
    list(steps = steps, map = map_df)
}

# ── biomaRt METHOD (Ensembl homology) ───────────────────────────────────────────
# Pulls the full species->human homolog table once (no per-gene filter), then
# intersects locally. Robust to large inputs; degrades gracefully if offline.
map_biomart <- function(native_ids, native_key, dataset, label) {
    suppressMessages(library(biomaRt))
    mart <- tryCatch(
        biomaRt::useEnsembl(biomart = "genes", dataset = dataset),
        error = function(e) tryCatch(
            biomaRt::useEnsembl(biomart = "genes", dataset = dataset, mirror = "useast"),
            error = function(e2) NULL))
    if (is.null(mart)) {
        cat(sprintf("  [biomaRt %s] could not connect to Ensembl — skipping\n", label))
        return(NULL)
    }
    attrs <- c(native_key, "hsapiens_homolog_associated_gene_name")
    tbl <- tryCatch(
        biomaRt::getBM(attributes = attrs, mart = mart),
        error = function(e) { cat("  [biomaRt", label, "] getBM failed:", conditionMessage(e), "\n"); NULL })
    if (is.null(tbl)) return(NULL)

    colnames(tbl) <- c("native_key", "human_symbol")
    tbl$human_symbol[tbl$human_symbol == ""] <- NA_character_
    # restrict to genes that are actually in our input
    tbl <- tbl[tbl$native_key %in% native_ids, , drop = FALSE]
    # first human ortholog per native gene (matches multiVals="first" elsewhere)
    tbl <- tbl[!duplicated(tbl$native_key), , drop = FALSE]

    hsym <- tbl$human_symbol[match(native_ids, tbl$native_key)]
    steps <- c(
        input_native = length(native_ids),
        has_ortholog = sum(!is.na(hsym)),
        unique_human = length(unique(hsym[!is.na(hsym)]))
    )
    map_df <- data.frame(
        species = label, native = native_ids,
        human_symbol = hsym, stringsAsFactors = FALSE)
    list(steps = steps, map = map_df)
}

# ════════════════════════════════════════════════════════════════════════════════
# RUN
# ════════════════════════════════════════════════════════════════════════════════
cat("Loading native inputs...\n")
mouse <- load_mouse_native()
rat   <- load_rat_native()
rat_expr <- rat[rat$expressed, , drop = FALSE]

cat(sprintf("  Mouse native universe (RSEM, eff.len>0): %d\n", nrow(mouse)))
cat(sprintf("  Rat featureCounts genes: %d (expressed: %d)\n", nrow(rat), nrow(rat_expr)))

# Shared native inputs for the container methods (biomaRt + orthogene), so all
# three methods map the exact same gene set.
write_csv(mouse, file.path(OUT_DIR, "native_input_mouse.csv"))               # ensembl, symbol
write_csv(rat_expr[, c("ensembl", "symbol")], file.path(OUT_DIR, "native_input_rat.csv"))  # symbol (==ensembl col)

# --- CURRENT method ---
cat("\n[CURRENT] mouse...\n")
cur_m <- map_current(mouse$symbol, org.Mm.eg.db, "Mus.musculus", "Mouse")
cat("[CURRENT] rat...\n")
cur_r <- map_current(rat_expr$symbol, org.Rn.eg.db, "Rattus.norvegicus", "Rat")

write_csv(cur_m$map, file.path(OUT_DIR, "current_map_mouse.csv"))
write_csv(cur_r$map, file.path(OUT_DIR, "current_map_rat.csv"))

# --- biomaRt method ---
bm_m <- bm_r <- NULL
if (RUN_BIOMART) {
    cat("\n[biomaRt] mouse (mmusculus_gene_ensembl, by Ensembl ID)...\n")
    bm_m <- map_biomart(mouse$ensembl, "ensembl_gene_id", "mmusculus_gene_ensembl", "Mouse")
    cat("[biomaRt] rat (rnorvegicus_gene_ensembl, by gene symbol)...\n")
    bm_r <- map_biomart(rat_expr$symbol, "external_gene_name", "rnorvegicus_gene_ensembl", "Rat")
    if (!is.null(bm_m)) write_csv(bm_m$map, file.path(OUT_DIR, "biomart_map_mouse.csv"))
    if (!is.null(bm_r)) write_csv(bm_r$map, file.path(OUT_DIR, "biomart_map_rat.csv"))
}

# ── ATTRITION TABLE (CURRENT method, per step, both species + combined) ──────────
human_m <- unique(cur_m$map$human_symbol[!is.na(cur_m$map$human_symbol)])
human_r <- unique(cur_r$map$human_symbol[!is.na(cur_r$map$human_symbol)])
union_h   <- union(human_m, human_r)
overlap_h <- intersect(human_m, human_r)

attr_tbl <- data.frame(
    Step = c("Input native genes",
             "-> source Entrez ID",
             "-> human Entrez ID",
             "-> human HGNC symbol",
             "Unique human genes"),
    Mouse = c(cur_m$steps["input_native"], cur_m$steps["has_src_entrez"],
              cur_m$steps["has_human_entrez"], cur_m$steps["has_hgnc"],
              cur_m$steps["unique_human"]),
    Rat = c(cur_r$steps["input_native"], cur_r$steps["has_src_entrez"],
            cur_r$steps["has_human_entrez"], cur_r$steps["has_hgnc"],
            cur_r$steps["unique_human"]),
    stringsAsFactors = FALSE
)
attr_tbl$Combined_union <- c(NA, NA, NA, NA, length(union_h))
attr_tbl$Combined_overlap <- c(NA, NA, NA, NA, length(overlap_h))

write_csv(attr_tbl, file.path(OUT_DIR, "attrition_current.csv"))

cat("\n══════════════════════════════════════════════════════════════════════\n")
cat("  CURRENT-method ortholog attrition (PEC mouse + rat)\n")
cat("══════════════════════════════════════════════════════════════════════\n")
print(attr_tbl, row.names = FALSE)
cat("\n  Combined union of unique human genes:   ", length(union_h), "\n")
cat("  Combined overlap (in BOTH species):     ", length(overlap_h), "\n")

# ── endpoint summary across available methods (for the merge step) ──────────────
endpoint <- data.frame(
    Method  = "current",
    Mouse_unique = length(human_m),
    Rat_unique   = length(human_r),
    Union_unique = length(union_h),
    Overlap_unique = length(overlap_h),
    stringsAsFactors = FALSE
)
if (!is.null(bm_m) || !is.null(bm_r)) {
    hm <- if (!is.null(bm_m)) unique(bm_m$map$human_symbol[!is.na(bm_m$map$human_symbol)]) else character(0)
    hr <- if (!is.null(bm_r)) unique(bm_r$map$human_symbol[!is.na(bm_r$map$human_symbol)]) else character(0)
    endpoint <- rbind(endpoint, data.frame(
        Method = "biomart",
        Mouse_unique = length(hm), Rat_unique = length(hr),
        Union_unique = length(union(hm, hr)),
        Overlap_unique = length(intersect(hm, hr)),
        stringsAsFactors = FALSE))
}
write_csv(endpoint, file.path(OUT_DIR, "endpoint_summary_host.csv"))
cat("\nEndpoint summary (host methods):\n"); print(endpoint, row.names = FALSE)
cat("\nWrote outputs to:", OUT_DIR, "\n")
