"""Podocyte experiment panel and cell-type-specific constants.

Single source of truth for the 4 podocyte perturbation experiments and
related metadata. Each entry carries every field any pipeline stage might
need (per-stage scripts read only the subset they care about).

To add a new cell type for re-running this pipeline, copy this file to
`glomerulus/configs/<new_cell>.py`, edit the dict, and change
`from glomerulus.configs.podocyte` to `from glomerulus.configs.<new_cell>`
in the consumer scripts.
"""

from __future__ import annotations


# Each record is the union of fields consumed across stages:
#   - perturbed / perturbation / cell_line  : universal
#   - file (basename)                       : per-experiment normalized counts CSV
#   - n_control                             : number of control samples (controls come first)
#   - controls / treated                    : exact sample column names (post-QC)
#   - deseq2_col                            : column name in experiments_DESeq2.csv
#   - pep_dir                               : PEP sample-table directory (where it exists)
EXPERIMENTS = {
    "VASN_KD": {
        "perturbed": "VASN",
        "perturbation": "KD",
        "cell_line": "Pod1",
        "file": "NGS21-103_PARCC_normalized_counts.csv",
        "n_control": 3,
        "controls": ["Scramble_1", "Scramble_3", "Scramble_4"],
        "treated":  ["SH.Vasn_1", "SH.Vasn_2", "SH.Vasn_3"],
        "deseq2_col": "PARCC",
        "pep_dir": None,
    },
    "LATS2_OE": {
        "perturbed": "LATS2",
        "perturbation": "OE",
        "cell_line": "Pod2",
        "file": "GSE114987_LATS2_normalized_counts.csv",
        "n_control": 4,
        "controls": ["GSM3161972", "GSM3161973", "GSM3161974", "GSM3161975"],
        "treated":  ["GSM3161976", "GSM3161977", "GSM3161978", "GSM3161979"],
        "deseq2_col": "LATS2",
        "pep_dir": "GSE114987",
    },
    "RARRES1_OE": {
        "perturbed": "RARRES1",
        "perturbation": "OE",
        "cell_line": "Pod3",
        "file": "GSE151484_RARRES1_OE_normalized_counts.csv",
        "n_control": 3,
        "controls": ["GSM4579271", "GSM4579272", "GSM4579273"],
        "treated":  ["GSM4579274", "GSM4579275", "GSM4579276"],
        "deseq2_col": "RARRES1_OE",
        "pep_dir": "GSE151484",
    },
    "GPR124_OE": {
        "perturbed": "GPR124",
        "perturbation": "OE",
        "cell_line": "Pod4",
        "file": "GSE280773_GPR124_normalized_counts.csv",
        "n_control": 3,
        "controls": ["NC-C1", "NC-C2", "NC-C3"],
        "treated":  ["OE-C1", "OE-C2", "OE-C3"],
        "deseq2_col": "GPR124_OE",
        "pep_dir": "GSE280773",
    },
}

PERTURBED_GENES = ["VASN", "LATS2", "RARRES1", "GPR124"]
CELL_LINES = ["Pod1", "Pod2", "Pod3", "Pod4"]
DISEASE_CIDS = ["C0017668"]   # Focal Segmental Glomerulosclerosis
TAXON_ID = 9606               # human

# Validation / readout genes from Pert_genes_val.tsv + pert_readout_uniq_genes.csv.
# These must be PKN nodes so the inferred network can be scored against the
# literature validation experiments. Protected during correlation filtering
# (edges rescued regardless of FDR significance).
READOUT_GENES = [
    "ACTA2", "ACTN4", "AKT1", "BECN1", "CCL2", "CD2AP", "CRB2", "CUBN",
    "CXCL8", "DACH1", "DES", "DNMT1", "E2F1", "EGFR", "FCGRT", "FN1",
    "GDF15", "HYOU1", "HSPA5", "IL1B", "ILK", "ITGB6", "KLF4", "LRP2",
    "MAFB", "MAGI2", "MAP1LC3B", "MAPK8", "MMP9", "NCK1", "NFKB1", "NPHS1",
    "NPHS2", "NUP160", "PIK3R1", "PODXL", "PRM1", "PTEN", "RICTOR", "RPS6",
    "KIAA0226", "SEC63", "SIRT1", "SIRT6", "SNAI1", "SQSTM1", "STAT3", "SYNPO",
    "TCF21", "TGFB1", "TJP1", "TRPC6", "VDR", "VEGFA", "WT1", "XBP1",
]

# Gene symbol overrides: validation set name → STRING preferred name.
# These genes appear under different symbols in STRING vs HGNC/literature.
STRING_RENAME_MAP = {
    "GRP170": "HYOU1",
    "RUBCN": "KIAA0226",
}

# Basename mapping for raw / ComBat-seq per-experiment count files
# (different from `file` which points to the normalized_counts_split dir)
RAW_COUNT_FILES = {
    "VASN_KD": "NGS21-103_PARCC.csv",
    "LATS2_OE": "GSE114987_LATS2.csv",
    "RARRES1_OE": "GSE151484_RARRES1_OE.csv",
    "GPR124_OE": "GSE280773_GPR124.csv",
}
