# ══════════════════════════════════════════════════════════════════════════════
# Ortholog-mapping comparison — MERGE/REPORT (host R, base only)
#
# Reads the per-method mapping CSVs written by compare_ortholog_mappings.R (host,
# CURRENT) and compare_ortholog_orthogene.R (container, biomaRt + orthogene),
# normalises native keys to gene symbol, and reports:
#   - endpoint table: unique human genes per method, per species + combined
#   - set overlap vs CURRENT (intersection / Jaccard / recall of CURRENT's set)
#   - per-gene agreement on the human symbol (where native keys are comparable)
#
# Usage:  Rscript compare_ortholog_merge.R
# ══════════════════════════════════════════════════════════════════════════════

OUT_DIR <- "/projects/mending/Raul/GlomerulusNetwork/data/pec_data/ortholog_comparison"
rd <- function(f) { p <- file.path(OUT_DIR, f); if (file.exists(p)) read.csv(p, stringsAsFactors = FALSE) else NULL }

# native_input_mouse provides the ensembl<->symbol bridge for biomaRt-mouse
nin_m <- rd("native_input_mouse.csv")
ens2sym <- setNames(nin_m$symbol, nin_m$ensembl)

# Load every method's per-species map, normalise native key to SYMBOL.
load_map <- function(file, species, native_is_ensembl = FALSE) {
    df <- rd(file); if (is.null(df)) return(NULL)
    nat <- if (native_is_ensembl) unname(ens2sym[df$native]) else df$native
    out <- data.frame(native = nat, human_symbol = df$human_symbol, stringsAsFactors = FALSE)
    out <- out[!is.na(out$native) & !is.na(out$human_symbol) & out$human_symbol != "", , drop = FALSE]
    out[!duplicated(out$native), , drop = FALSE]
}

methods <- list(
    current   = list(Mouse = load_map("current_map_mouse.csv", "Mouse"),
                     Rat   = load_map("current_map_rat.csv", "Rat")),
    biomart   = list(Mouse = load_map("biomart_map_mouse.csv", "Mouse", native_is_ensembl = TRUE),
                     Rat   = load_map("biomart_map_rat.csv", "Rat")),
    orthogene_gprofiler  = list(Mouse = load_map("orthogene_gprofiler_map_mouse.csv", "Mouse"),
                                Rat   = load_map("orthogene_gprofiler_map_rat.csv", "Rat")),
    orthogene_homologene = list(Mouse = load_map("orthogene_homologene_map_mouse.csv", "Mouse"),
                                Rat   = load_map("orthogene_homologene_map_rat.csv", "Rat"))
)

uh <- function(df) if (is.null(df)) character(0) else unique(df$human_symbol)

# ── ENDPOINT: unique human genes per method ─────────────────────────────────────
endpoint <- do.call(rbind, lapply(names(methods), function(mn) {
    hm <- uh(methods[[mn]]$Mouse); hr <- uh(methods[[mn]]$Rat)
    data.frame(Method = mn, Mouse = length(hm), Rat = length(hr),
               Union = length(union(hm, hr)), Overlap_both = length(intersect(hm, hr)),
               stringsAsFactors = FALSE)
}))

# ── SET OVERLAP vs CURRENT (per species, on unique human gene sets) ─────────────
cur <- methods[["current"]]
set_overlap <- do.call(rbind, lapply(setdiff(names(methods), "current"), function(mn) {
    do.call(rbind, lapply(c("Mouse", "Rat"), function(sp) {
        a <- uh(cur[[sp]]); b <- uh(methods[[mn]][[sp]])
        inter <- length(intersect(a, b)); uni <- length(union(a, b))
        data.frame(method = mn, species = sp,
                   current_n = length(a), method_n = length(b),
                   intersection = inter,
                   jaccard = if (uni) round(inter/uni, 3) else NA,
                   recall_of_current = if (length(a)) round(100*inter/length(a), 1) else NA,
                   stringsAsFactors = FALSE)
    }))
}))

# ── PER-GENE AGREEMENT on human symbol vs CURRENT ───────────────────────────────
agreement <- do.call(rbind, lapply(setdiff(names(methods), "current"), function(mn) {
    do.call(rbind, lapply(c("Mouse", "Rat"), function(sp) {
        o <- methods[[mn]][[sp]]; c0 <- cur[[sp]]
        if (is.null(o) || is.null(c0)) return(NULL)
        m <- merge(c0, o, by = "native", suffixes = c("_cur", "_oth"))
        if (!nrow(m)) return(data.frame(method=mn, species=sp, n_compared=0, n_agree=0, pct_agree=NA))
        data.frame(method = mn, species = sp, n_compared = nrow(m),
                   n_agree = sum(m$human_symbol_cur == m$human_symbol_oth),
                   pct_agree = round(100*mean(m$human_symbol_cur == m$human_symbol_oth), 1),
                   stringsAsFactors = FALSE)
    }))
}))

write.csv(endpoint, file.path(OUT_DIR, "final_endpoint.csv"), row.names = FALSE)
write.csv(set_overlap, file.path(OUT_DIR, "final_set_overlap.csv"), row.names = FALSE)
write.csv(agreement, file.path(OUT_DIR, "final_agreement.csv"), row.names = FALSE)

cat("══════════════════════════════════════════════════════════════════════\n")
cat("  ENDPOINT — unique human genes per method (PEC mouse + rat)\n")
cat("══════════════════════════════════════════════════════════════════════\n")
print(endpoint, row.names = FALSE)
cat("\n  SET OVERLAP vs CURRENT (unique human gene sets)\n")
cat("  ────────────────────────────────────────────────────────────────────\n")
print(set_overlap, row.names = FALSE)
cat("\n  PER-GENE AGREEMENT on human symbol vs CURRENT\n")
cat("  ────────────────────────────────────────────────────────────────────\n")
print(agreement, row.names = FALSE)
cat("\nWrote final_*.csv to:", OUT_DIR, "\n")
