# orthologs_to_human.R
#
# Reusable mouse/rat -> human (HGNC) ortholog recovery, factored out of
# exp_PEC_deseq.R so both the DESeq path and the raw-counts-for-ComBat path
# share one consistent implementation.
#
# Pipeline: native SYMBOL -> source Entrez (SYMBOL, with ALIAS fallback for
# renamed genes like Ctgf->Ccn2) -> human Entrez via Orthology.eg.db ->
# human SYMBOL via org.Hs.eg.db. Multiple source rows mapping to the same
# human symbol are summed (rowsum).
#
# CAVEAT: sum aggregation can inflate counts for genes with large paralog
# families (olfactory receptors, histone clusters). DESeq size-factor
# normalisation corrects per-sample depth but not per-gene aggregation bias.
# Acceptable for PEC where paralog-heavy genes are unlikely drivers.
#
# Restricted to mouse and rat only (the from_col branch errors otherwise).
#
# Source this file for the functions:
#   source("orthologs_to_human.R")
#   org <- species_orgdb("mouse")
#   human <- aggregate_counts_to_human(counts, native_symbols, org)

suppressPackageStartupMessages({
  library(AnnotationDbi)
  library(org.Mm.eg.db)
  library(org.Rn.eg.db)
  library(Orthology.eg.db)
  library(org.Hs.eg.db)
})

# Map a species label to its OrgDb (mouse/rat only).
species_orgdb <- function(species) {
  switch(species,
    mouse = org.Mm.eg.db,
    rat   = org.Rn.eg.db,
    stop("Unsupported species (mouse/rat only): ", species)
  )
}

# Resolve Ensembl IDs to gene symbols using an OrgDb, with an Excel-provided
# map as primary source and OrgDb (ENSEMBL keytype) as fallback.
resolve_symbols <- function(ensembl_ids, excel_map, excel_sym_col, orgdb,
                            id_col = "ensembl_gene_id") {
  excel_sym <- excel_map[[excel_sym_col]][match(ensembl_ids, excel_map[[id_col]])]
  excel_sym[excel_sym == ""] <- NA_character_

  need_lookup <- ensembl_ids[is.na(excel_sym)]
  orgdb_sym <- rep(NA_character_, length(ensembl_ids))
  if (length(need_lookup) > 0) {
    looked_up <- suppressMessages(AnnotationDbi::mapIds(
      orgdb, keys = unique(need_lookup), column = "SYMBOL",
      keytype = "ENSEMBL", multiVals = "first"
    ))
    orgdb_sym[is.na(excel_sym)] <- looked_up[need_lookup]
  }
  dplyr::coalesce(excel_sym, orgdb_sym)
}

# Aggregate a native count matrix (rows = native symbols) to human HGNC symbols.
# Returns an integer matrix with human-symbol rownames.
aggregate_counts_to_human <- function(counts_matrix, native_symbols, from_org) {
  # 1. Native symbol -> source Entrez (SYMBOL first, ALIAS fallback)
  unique_syms <- unique(native_symbols[!is.na(native_symbols)])
  src_entrez <- suppressMessages(AnnotationDbi::mapIds(
    from_org, keys = unique_syms, column = "ENTREZID",
    keytype = "SYMBOL", multiVals = "first"
  ))

  unmapped_syms <- names(src_entrez)[is.na(src_entrez)]
  if (length(unmapped_syms) > 0) {
    alias_entrez <- tryCatch(
      suppressMessages(AnnotationDbi::mapIds(
        from_org, keys = unmapped_syms, column = "ENTREZID",
        keytype = "ALIAS", multiVals = "first"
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

  # 2. Source Entrez -> human Entrez via Orthology.eg.db
  valid_entrez <- as.character(unique(src_entrez_vec[!is.na(src_entrez_vec)]))
  from_col <- if (identical(from_org, org.Mm.eg.db)) {
    "Mus.musculus"
  } else if (identical(from_org, org.Rn.eg.db)) {
    "Rattus.norvegicus"
  } else {
    stop("Unsupported organism database (mouse/rat only)")
  }
  human_entrez_map <- suppressMessages(AnnotationDbi::mapIds(
    Orthology.eg.db, keys = valid_entrez, column = "Homo.sapiens",
    keytype = from_col, multiVals = "first"
  ))
  human_entrez_vec <- as.character(unname(human_entrez_map[src_entrez_vec]))

  # 3. Human Entrez -> human symbol
  valid_human <- unique(human_entrez_vec[!is.na(human_entrez_vec)])
  human_sym_map <- suppressMessages(AnnotationDbi::mapIds(
    org.Hs.eg.db, keys = valid_human, column = "SYMBOL",
    keytype = "ENTREZID", multiVals = "first"
  ))
  human_symbols <- unname(human_sym_map[human_entrez_vec])

  # 4. Drop unmapped rows, 5. sum-aggregate collisions
  keep <- !is.na(human_symbols)
  cat("Aggregation:", sum(!is.na(native_symbols)), "source rows ->")
  agg <- rowsum(counts_matrix[keep, , drop = FALSE], group = human_symbols[keep])
  storage.mode(agg) <- "integer"
  cat("", nrow(agg), "human gene rows\n")
  agg
}
