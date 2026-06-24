"""Glomerulus experiment panel and cell-type-specific constants.

Five experiments for glomerulus Boolean network inference:
  - Exp 1: Internal Human Glom FSGS vs CTRL (RNA-seq, 8+6 samples)
  - Exp 2: Internal Mouse Glom VASN KO vs WT (RNA-seq RSEM, mouse→human, 5+5)
  - Exp 3a: GSE104948 GPL22945 FSGS vs LD (microarray, 18+16)
  - Exp 3b: GSE104948 GPL24120 FSGS vs LD (microarray, 3+8)
  - Exp 4: GSE104066 NEPTUNE FSGS vs LD (microarray, 6+48)

Mixed platforms: RNA-seq (1-2) + microarray (3a, 3b, 4).
Binarization: DESeq2 for RNA-seq, limma for microarray.
Correlation: per-experiment Spearman + Fisher combination (all 5 experiments).
"""

from __future__ import annotations


EXPERIMENTS = {
    "HumanGlom_FSGS": {
        "perturbed": "FSGS",
        "perturbation": "OE",
        "cell_line": "GlomHuman",
        "file": "HumanGlom_FSGS.csv",
        "n_control": 8,
        "platform": "rnaseq",
    },
    "MouseGlom_VASN_KO": {
        "perturbed": "VASN",
        "perturbation": "KD",
        "cell_line": "GlomMouse",
        "file": "MouseGlom_VASN_KO.csv",
        "n_control": 5,
        "platform": "rnaseq",
        "species": "mouse",
    },
    "GSE104948_GPL22945_FSGS": {
        "perturbed": "FSGS",
        "perturbation": "OE",
        "cell_line": "GlomERCB1",
        "file": "GSE104948_GPL22945_FSGS.csv",
        "n_control": 18,
        "platform": "microarray",
    },
    "GSE104948_GPL24120_FSGS": {
        "perturbed": "FSGS",
        "perturbation": "OE",
        "cell_line": "GlomERCB2",
        "file": "GSE104948_GPL24120_FSGS.csv",
        "n_control": 3,
        "platform": "microarray",
    },
    "GSE104066_NEPTUNE_FSGS": {
        "perturbed": "FSGS",
        "perturbation": "OE",
        "cell_line": "GlomNEPTUNE",
        "file": "GSE104066_NEPTUNE_FSGS.csv",
        "n_control": 6,
        "platform": "microarray",
    },
}

PERTURBED_GENES = ["VASN", "FSGS"]
CELL_LINES = ["GlomHuman", "GlomMouse", "GlomERCB1", "GlomERCB2", "GlomNEPTUNE"]
DISEASE_CIDS = ["C0017668"]   # Focal Segmental Glomerulosclerosis
TAXON_ID = 9606               # human (all mapped to HGNC)

# Validation + readout + advisor genes: protected during correlation filtering.
# Sources:
#   - 56 experiments from Pert_genes_val_Glom_ALL.tsv (mesangial + endothelial + whole-glom)
#   - 35 genes from advisor's GenelistPodocytePL_comparisons.csv
#   - Perturbed + readout genes from all validation experiments
READOUT_GENES = [
    "ACTA2", "ADIPOQ", "AGER", "AGT", "AHR", "ANGPT1", "ANGPT2", "ANXA1",
    "ARMH4", "ARNTL", "BHLHE41", "CASP3", "CASP9", "CCL2", "CCL5", "CCNA2",
    "CCNB1", "CCND1", "CD2AP", "CDH5", "CDKN1A", "CDKN1B", "CDKN1C",
    "COL1A1", "COL1A2", "COL4A1", "COL4A3", "COL4A4", "CRB2", "CTNNB1",
    "CXCL10", "CYLD", "DBP", "DIAPH3", "EGLN1", "EGR1", "EPAS1", "ETS1",
    "EZH2", "F3", "FABP3", "FN1", "FOXC2", "FOXO1", "HIF1A", "IER3",
    "IGFBP5", "IGHG1", "IL10", "IL18", "IL1B", "IL6", "ITGA1", "ITGA3",
    "ITGA8", "KL", "KLF4", "LAMB2", "LMX1B", "MAFB", "MDM2", "METTL14",
    "MFSD2A", "MKI67", "MMP2", "MMP7", "MMP9", "NES", "NFAT5", "NFE2L2",
    "NFKB1", "NPHS1", "NPHS2", "NTRK1", "ORAI1", "PAX2", "PCNA", "PCSK9",
    "PECAM1", "PIEZO2", "PODXL", "PROS1", "PTEN", "PTGER4", "PTPRO",
    "S100B", "SBP1", "SDC4", "SELE", "SEMA3G", "SERPINE1", "SIRT3",
    "SLC2A1", "SMAD3", "SMAD7", "SRC", "STAT3", "SYNPO", "TCF21", "TEK",
    "TFPI2", "TGFB1", "TGFB2", "TGFB3", "TGFBR3", "TLR4", "TNF", "TRIM27",
    "TRPC6", "USP40", "VASN", "VCAM1", "VDR", "VEGFA", "VIM", "WT1",
]

STRING_RENAME_MAP: dict[str, str] = {}
