"""PEC (parietal epithelial cell) experiment panel and cell-type-specific constants.

Single source of truth for the 2 PEC perturbation experiments and related
metadata, mirroring `glomerulus/configs/podocyte.py`. Each entry carries every
field any pipeline stage might need (per-stage scripts read only the subset they
care about).

These are cross-species experiments mapped to human HGNC symbols:
  - PEC_EGFR_OE : Mouse PEC, HB-EGF over-expression (NGS23-014 RSEM), 3 ctrl + 3 treated.
  - PEC_TGFB1_OE: Rat PEC, TGF-beta1 over-expression, 5 ctrl + 5 treated.

The `file` basenames point at the human-ortholog normalized counts produced by
exp_PEC_deseq.R (sum-aggregated mouse/rat -> human). Sample column names are the
exact headers in those CSVs (the rat columns keep their "_count" suffix).

To re-run for another cell type, copy this file to `glomerulus/configs/<cell>.py`,
edit the dict, and switch the `from glomerulus.configs.pec` import in the consumers.
"""

from __future__ import annotations


EXPERIMENTS = {
    "PEC_EGFR_OE": {
        "perturbed": "EGFR",
        "perturbation": "OE",
        "cell_line": "PECMouse",
        "species": "mouse",
        "file": "NGS23-014_PEC_EGFR_OE.csv",
        "n_control": 3,
        "controls": ["DMSO_1", "DMSO_2", "DMSO_3"],
        "treated":  ["EGFR_1", "EGFR_2", "EGFR_3"],
        "deseq2_col": "PEC_EGFR_OE",
        "deseq2_binarized": "PARCC_DESeq2_PEC_EGFR_OE_results_binarized_human.csv",
        "pep_dir": None,
    },
    "PEC_TGFB1_OE": {
        "perturbed": "TGFB1",
        "perturbation": "OE",
        "cell_line": "PECRat",
        "species": "rat",
        "file": "Rat_PEC_TGFB1_OE.csv",
        "n_control": 5,
        "controls": ["BL_48_1_count", "BL_48_3_count", "BL_48_4_count",
                     "BL_48_5_count", "BL_48_6_count"],
        "treated":  ["TGFb_48_1_count", "TGFb_48_3_count", "TGFb_48_4_count",
                     "TGFb_48_5_count", "TGFb_48_6_count"],
        "deseq2_col": "PEC_TGFB1_OE",
        "deseq2_binarized": "PARCC_DESeq2_PEC_TGFB1_OE_results_binarized_human.csv",
        "pep_dir": None,
    },
}

CELL_LINES = ["PECMouse", "PECRat"]
DISEASE_CIDS = ["C0017668"]   # Focal Segmental Glomerulosclerosis (shared glomerular disease context)
TAXON_ID = 9606               # human (orthologs mapped to HGNC)

# Perturbed genes are always kept in the PKN (protected during correlation filtering).
PERTURBED_GENES = ["EGFR", "TGFB1"]

# Validation / readout genes: the unique perturbed+readout gene set from the 14
# literature PEC perturbation experiments in
# data/pec_data/validation_data/Pert_genes_val_PEC.tsv. These must be PKN nodes so
# the inferred network can be scored against those experiments. MIR193A is excluded
# (a microRNA, not a STRING protein node — represent as a regulatory edge to WT1 later).
READOUT_GENES = [
    "ACTN4", "ALB", "CAV1", "CD24", "CD44", "CD9", "CLDN1", "COL1A1", "COL4A1",
    "CSF1", "CSF1R", "CTNNB1", "CXCL12", "CXCR4", "FN1", "HSPG2", "IL1B", "ITGA1",
    "ITGA10", "ITGA3", "ITGB1", "ITGB3", "ITGB6", "LAMA1", "LRP2", "MAPK1", "MAPK3",
    "MIF", "NFKB1", "NFKB2", "NID1", "NPHS1", "NPHS2", "NR3C2", "PAX2", "PAX8",
    "PODXL", "PROM1", "RARA", "RELA", "SYNPO", "TCF21", "TGFB1", "UCHL1", "WT1", "YY1",
]

# Manual symbol overrides applied right before the STRING query (orig -> STRING name).
# EGFR and TGFB1 are canonical HGNC symbols recognised by STRING v11.5, so none needed.
STRING_RENAME_MAP: dict[str, str] = {}
