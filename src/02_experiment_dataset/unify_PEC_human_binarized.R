# ──────────────────────────────────────────────────────────────────────────────
# Unify the 3 human-ortholog binarized CSVs into a single NORDic-format file.
#
# Inputs (all in human-symbol space):
#   1. PARCC_DESeq2_PEC_EGFR_OE_results_binarized_human.csv  (mouse HB-EGF)
#   2. PARCC_DESeq2_PEC_TGFB1_OE_results_binarized_human.csv (rat TGFB1)
#   3. PARCC_DESeq2_PEC_baseline_binarized.csv                (combined)
#
# Output:
#   PARCC_DESeq2_PEC_all_human_binarized.csv
#     — full outer join on Gene, with NORDic 5-row metadata header
# ──────────────────────────────────────────────────────────────────────────────

library(readr)
library(dplyr)

# PEC_DIR <- "/Users/raulduran/Documents/M2_GENIOMHE/stage_IBENS/GlomerulusNetwork/data/PEC"  # Mac
PEC_DIR <- "/projects/mending/Raul/GlomerulusNetwork/data/PEC"  # Cluster

# ── Read each binarized file ─────────────────────────────────────────────────
read_binarized <- function(path) {
    raw <- read_csv(path, col_types = cols(.default = "c"))
    header <- raw[1:5, ]
    data   <- raw[-(1:5), ]
    list(header = header, data = data)
}

mouse_h <- read_binarized(file.path(PEC_DIR, "PARCC_DESeq2_PEC_EGFR_OE_results_binarized_human.csv"))
rat_h   <- read_binarized(file.path(PEC_DIR, "PARCC_DESeq2_PEC_TGFB1_OE_results_binarized_human.csv"))
comb    <- read_binarized(file.path(PEC_DIR, "PARCC_DESeq2_PEC_baseline_binarized.csv"))

# ── Merge data rows (full outer join) ────────────────────────────────────────
merged <- mouse_h$data %>%
    full_join(rat_h$data, by = "Gene") %>%
    full_join(comb$data, by = "Gene")

# Replace NA with "" for NORDic compatibility
merged[is.na(merged)] <- ""

# ── Build unified NORDic header ──────────────────────────────────────────────
# Columns: Gene, PEC_EGFR_OE, PEC_TGFB1_OE, PEC_baseline
unified_header <- data.frame(
    Gene         = c("annotation", "perturbed", "perturbation", "cell_line", "sigid"),
    PEC_EGFR_OE  = c("2", "EGFR", "OE", "PEC_Mouse", "NGS23-014"),
    PEC_TGFB1_OE = c("2", "TGFB1", "OE", "PEC_Rat", "Rat_TGFB1"),
    PEC_baseline = c("1", "None", "None", "PEC", "PEC_baseline"),
    stringsAsFactors = FALSE
)

unified <- bind_rows(unified_header, merged)

out_path <- file.path(PEC_DIR, "PARCC_DESeq2_PEC_all_human_binarized.csv")
write_csv(unified, out_path)

cat("Wrote:", out_path, "\n")
cat("Total genes:", nrow(merged), "\n")
cat("Columns:", paste(colnames(unified), collapse = ", "), "\n\n")

# ── Summary statistics ───────────────────────────────────────────────────────
cat("═══════════════════════════════════════════════════════════════\n")
cat("  PEC DESeq2 Summary\n")
cat("═══════════════════════════════════════════════════════════════\n\n")

# Per-experiment stats
experiments <- list(
    list(
        name = "Mouse (HB-EGF OE)",
        native_file = file.path(PEC_DIR, "PARCC_DESeq2_PEC_EGFR_OE_results_binarized.csv"),
        human_file  = file.path(PEC_DIR, "PARCC_DESeq2_PEC_EGFR_OE_results_binarized_human.csv"),
        col = "PEC_EGFR_OE"
    ),
    list(
        name = "Rat (TGFB1 OE)",
        native_file = file.path(PEC_DIR, "PARCC_DESeq2_PEC_TGFB1_OE_results_binarized.csv"),
        human_file  = file.path(PEC_DIR, "PARCC_DESeq2_PEC_TGFB1_OE_results_binarized_human.csv"),
        col = "PEC_TGFB1_OE"
    ),
    list(
        name = "Combined baseline",
        native_file = NULL,
        human_file  = file.path(PEC_DIR, "PARCC_DESeq2_PEC_baseline_binarized.csv"),
        col = "PEC_baseline"
    )
)

rows <- list()
for (exp in experiments) {
    # Human stats
    h <- read_binarized(exp$human_file)
    h_total <- nrow(h$data)
    h_up    <- sum(h$data[[exp$col]] == "1", na.rm = TRUE)
    h_down  <- sum(h$data[[exp$col]] == "0", na.rm = TRUE)
    h_deg   <- h_up + h_down

    # Native stats (if applicable)
    if (!is.null(exp$native_file)) {
        n <- read_binarized(exp$native_file)
        n_col   <- setdiff(colnames(n$data), "Gene")
        n_total <- nrow(n$data)
        n_up    <- sum(n$data[[n_col]] == "1", na.rm = TRUE)
        n_down  <- sum(n$data[[n_col]] == "0", na.rm = TRUE)
        n_deg   <- n_up + n_down
    } else {
        n_total <- NA; n_up <- NA; n_down <- NA; n_deg <- NA
    }

    rows[[length(rows) + 1]] <- data.frame(
        Experiment   = exp$name,
        Native_Genes = ifelse(is.na(n_total), "—", format(n_total, big.mark = ",")),
        Native_DEGs  = ifelse(is.na(n_deg), "—",
            paste0(n_deg, " (↑", n_up, " ↓", n_down, ")")),
        Human_Genes  = format(h_total, big.mark = ","),
        Human_DEGs   = paste0(h_deg, " (↑", h_up, " ↓", h_down, ")"),
        stringsAsFactors = FALSE
    )
}

summary_df <- bind_rows(rows)

# Add unified row
unified_total <- nrow(merged)
unified_any_deg <- sum(
    merged$PEC_EGFR_OE != "" | merged$PEC_TGFB1_OE != "" | merged$PEC_baseline != ""
)
unified_all_three <- sum(
    merged$PEC_EGFR_OE != "" & merged$PEC_TGFB1_OE != "" & merged$PEC_baseline != ""
)

summary_df <- bind_rows(summary_df, data.frame(
    Experiment   = "Unified (outer join)",
    Native_Genes = "—",
    Native_DEGs  = "—",
    Human_Genes  = format(unified_total, big.mark = ","),
    Human_DEGs   = paste0(unified_any_deg, " (any exp)"),
    stringsAsFactors = FALSE
))

print(summary_df, right = FALSE)

cat("\nGenes binarized in ALL 3 experiments:", unified_all_three, "\n")
