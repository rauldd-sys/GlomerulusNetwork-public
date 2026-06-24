# ══════════════════════════════════════════════════════════════════════════════
# Ortholog-mapping comparison — CONTAINER arm (R 4.5, bioc_R45.sif)
#
# Runs the two reference methods (biomaRt Ensembl-homology, orthogene) on the
# EXACT native inputs the host arm wrote, then merges with the host CURRENT
# maps into a final endpoint + agreement comparison.
#
# Run:
#   SIF=/import/bc_workspaces/biocomp/duran/bioc_R45.sif
#   singularity exec -B /import -B /projects -B /users \
#     --env R_LIBS_USER=/users/biocomp/duran/Rlibs_R45 $SIF \
#     Rscript .../compare_ortholog_orthogene.R
# ══════════════════════════════════════════════════════════════════════════════

.libPaths(c("/users/biocomp/duran/Rlibs_R45", .libPaths()))
suppressMessages({ library(readr); library(dplyr) })

OUT_DIR <- "/projects/mending/Raul/GlomerulusNetwork/data/pec_data/ortholog_comparison"

mouse_in <- read_csv(file.path(OUT_DIR, "native_input_mouse.csv"), show_col_types = FALSE)
rat_in   <- read_csv(file.path(OUT_DIR, "native_input_rat.csv"),   show_col_types = FALSE)
cat(sprintf("Native inputs: mouse=%d, rat=%d\n", nrow(mouse_in), nrow(rat_in)))

# ── biomaRt arm ─────────────────────────────────────────────────────────────────
# Pull the full species->human homolog table once, intersect locally.
biomart_map <- function(native_ids, native_key, dataset, label) {
    suppressMessages(library(biomaRt))
    mart <- tryCatch(biomaRt::useEnsembl(biomart = "genes", dataset = dataset),
        error = function(e) tryCatch(
            biomaRt::useEnsembl(biomart = "genes", dataset = dataset, mirror = "useast"),
            error = function(e2) NULL))
    if (is.null(mart)) { cat("  [biomaRt", label, "] no connection\n"); return(NULL) }
    tbl <- tryCatch(
        biomaRt::getBM(attributes = c(native_key, "hsapiens_homolog_associated_gene_name"),
                       mart = mart),
        error = function(e) { cat("  [biomaRt", label, "] getBM:", conditionMessage(e), "\n"); NULL })
    if (is.null(tbl)) return(NULL)
    colnames(tbl) <- c("native", "human_symbol")
    tbl$human_symbol[tbl$human_symbol == ""] <- NA_character_
    tbl <- tbl[tbl$native %in% native_ids & !is.na(tbl$human_symbol), , drop = FALSE]
    tbl <- tbl[!duplicated(tbl$native), , drop = FALSE]
    hsym <- tbl$human_symbol[match(native_ids, tbl$native)]
    data.frame(species = label, native = native_ids, human_symbol = hsym,
               stringsAsFactors = FALSE)
}

# ── orthogene arm ───────────────────────────────────────────────────────────────
# map_orthologs returns a frame whose columns vary by version/method; detect the
# input + ortholog columns rather than hardcoding names.
orthogene_map <- function(genes, input_species, method, label) {
    suppressMessages(library(orthogene))
    res <- tryCatch(
        orthogene::map_orthologs(genes = unique(genes),
                                 input_species = input_species,
                                 output_species = "human",
                                 method = method),
        error = function(e) { cat("  [orthogene", method, label, "]:", conditionMessage(e), "\n"); NULL })
    if (is.null(res) || nrow(res) == 0) return(NULL)
    cc <- colnames(res)
    char_cols <- cc[sapply(res, is.character)]
    in_col  <- char_cols[which.max(sapply(char_cols, function(c) sum(res[[c]] %in% genes)))]
    cand <- setdiff(char_cols, in_col)
    pref <- intersect(c("ortholog_gene", "ortholog", "target_gene", "target", "Gene.Symbol"), cand)
    out_col <- if (length(pref) > 0) pref[1] else cand[which.max(sapply(cand, function(c) length(unique(res[[c]]))))]
    cat(sprintf("  [orthogene %s %s] cols: in=%s out=%s\n", method, label, in_col, out_col))
    df <- data.frame(species = label,
                     native = res[[in_col]],
                     human_symbol = res[[out_col]],
                     stringsAsFactors = FALSE)
    # restrict to the native genes we asked about; first ortholog per input
    df <- df[df$native %in% genes & !is.na(df$human_symbol) & df$human_symbol != "", , drop = FALSE]
    df[!duplicated(df$native), , drop = FALSE]
}

unique_h <- function(df) if (is.null(df)) 0L else length(unique(df$human_symbol[!is.na(df$human_symbol)]))
mapped_n <- function(df) if (is.null(df)) 0L else sum(!is.na(df$human_symbol))

# ════════════════════════════════════════════════════════════════════════════════
results <- list()   # method -> list(mouse=df, rat=df)

cat("\n[biomaRt] mouse...\n")
bm_m <- biomart_map(mouse_in$ensembl, "ensembl_gene_id", "mmusculus_gene_ensembl", "Mouse")
cat("[biomaRt] rat...\n")
bm_r <- biomart_map(rat_in$symbol, "external_gene_name", "rnorvegicus_gene_ensembl", "Rat")
if (!is.null(bm_m)) write_csv(bm_m, file.path(OUT_DIR, "biomart_map_mouse.csv"))
if (!is.null(bm_r)) write_csv(bm_r, file.path(OUT_DIR, "biomart_map_rat.csv"))
results[["biomart"]] <- list(mouse = bm_m, rat = bm_r)

for (m in c("homologene", "gprofiler")) {
    cat(sprintf("\n[orthogene:%s] mouse...\n", m))
    om <- orthogene_map(mouse_in$symbol, "mouse", m, "Mouse")
    cat(sprintf("[orthogene:%s] rat...\n", m))
    orr <- orthogene_map(rat_in$symbol, "rat", m, "Rat")
    if (!is.null(om))  write_csv(om,  file.path(OUT_DIR, sprintf("orthogene_%s_map_mouse.csv", m)))
    if (!is.null(orr)) write_csv(orr, file.path(OUT_DIR, sprintf("orthogene_%s_map_rat.csv", m)))
    results[[paste0("orthogene_", m)]] <- list(mouse = om, rat = orr)
}

# ── pull in the host CURRENT maps ───────────────────────────────────────────────
cur_m <- read_csv(file.path(OUT_DIR, "current_map_mouse.csv"), show_col_types = FALSE)
cur_r <- read_csv(file.path(OUT_DIR, "current_map_rat.csv"),   show_col_types = FALSE)
results[["current"]] <- list(
    mouse = data.frame(species="Mouse", native=cur_m$native, human_symbol=cur_m$human_symbol),
    rat   = data.frame(species="Rat",   native=cur_r$native, human_symbol=cur_r$human_symbol))

# ── ENDPOINT SUMMARY across all methods ─────────────────────────────────────────
summ <- do.call(rbind, lapply(names(results), function(mn) {
    mm <- results[[mn]]$mouse; rr <- results[[mn]]$rat
    hm <- if (is.null(mm)) character(0) else unique(mm$human_symbol[!is.na(mm$human_symbol)])
    hr <- if (is.null(rr)) character(0) else unique(rr$human_symbol[!is.na(rr$human_symbol)])
    data.frame(Method = mn,
               Mouse_mapped = mapped_n(mm), Mouse_unique = length(hm),
               Rat_mapped = mapped_n(rr),   Rat_unique = length(hr),
               Union_unique = length(union(hm, hr)),
               Overlap_unique = length(intersect(hm, hr)),
               stringsAsFactors = FALSE)
}))
write_csv(summ, file.path(OUT_DIR, "endpoint_summary_all.csv"))
cat("\n══════════════════════════════════════════════════════════════════════\n")
cat("  Endpoint comparison across methods (unique human genes)\n")
cat("══════════════════════════════════════════════════════════════════════\n")
print(summ, row.names = FALSE)

# ── PAIRWISE AGREEMENT vs CURRENT (per native gene) ─────────────────────────────
agree_vs_current <- function(other, cur, sp) {
    if (is.null(other)) return(NULL)
    m <- merge(cur[, c("native","human_symbol")], other[, c("native","human_symbol")],
               by = "native", suffixes = c("_cur","_oth"))
    both <- m[!is.na(m$human_symbol_cur) & !is.na(m$human_symbol_oth), , drop = FALSE]
    data.frame(species = sp, n_compared = nrow(both),
               n_agree = sum(both$human_symbol_cur == both$human_symbol_oth),
               pct_agree = if (nrow(both)) round(100*mean(both$human_symbol_cur == both$human_symbol_oth),1) else NA,
               stringsAsFactors = FALSE)
}
agr <- do.call(rbind, lapply(setdiff(names(results), "current"), function(mn) {
    a <- rbind(agree_vs_current(results[[mn]]$mouse, results[["current"]]$mouse, "Mouse"),
               agree_vs_current(results[[mn]]$rat,   results[["current"]]$rat,   "Rat"))
    if (is.null(a)) return(NULL)
    a$method <- mn; a
}))
write_csv(agr, file.path(OUT_DIR, "agreement_vs_current.csv"))
cat("\nPer-gene agreement of each method vs CURRENT:\n")
print(agr, row.names = FALSE)
cat("\nWrote outputs to:", OUT_DIR, "\n")
