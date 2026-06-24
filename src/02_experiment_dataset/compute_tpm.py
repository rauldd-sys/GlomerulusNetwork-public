#!/usr/bin/env python3
"""
compute_tpm.py
==============
Build per-experiment TPM matrices keyed by HGNC symbol, written to
models/podocyte/tpm/. Handles four different upstream formats:

  - PARCC (RSEM):           per-sample .genes.results files, TPM column
  - GSE114987 (LATS2):      GEO-supplied TPM tsv (NCBI GeneID rows)
  - GSE151484 (RARRES1_OE): GEO-supplied TPM tsv, subset to the 6 OE samples
  - GSE280773 (GPR124):     featureCounts raw counts -> TPM via Length column

Usage:
    conda run -n test_NORDic python compute_tpm.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = PROJECT_ROOT / "data"
PODOCYTE_DATA_DIR = DATA_DIR / "podocyte_data"
TPM_OUT_DIR = PROJECT_ROOT / "models" / "podocyte" / "tpm"
TPM_OUT_DIR.mkdir(parents=True, exist_ok=True)

# Annotation sources
PARCC_ANNOT = (
    DATA_DIR / "PARCC"
    / "NGS21-103_Human_podocyte_VasnKO_vs_CT_ensemblGRCh38r101_deseq2_NormalizedMatrix.tsv"
)
NCBI_ANNOT = DATA_DIR / "geo_downloads" / "gene_id_to_symbol_cache.tsv"

# PARCC RSEM input
RSEM_DIR = DATA_DIR / "PARCC" / "raw" / "Donnees RSEM brutes NGS21-103 shVASN Humain"
PARCC_SAMPLES = {
    "Scramble_1": "Scramble_1_S11.resultsRSEM.genes.results",
    "Scramble_3": "Scramble_3_S13.resultsRSEM.genes.results",
    "Scramble_4": "Scramble_4_S14.resultsRSEM.genes.results",
    "SH.Vasn_1":  "SH-Vasn_1_S15.resultsRSEM.genes.results",
    "SH.Vasn_2":  "SH-Vasn_2_S16.resultsRSEM.genes.results",
    "SH.Vasn_3":  "SH-Vasn_3_S17.resultsRSEM.genes.results",
}

# GEO-supplied TPM
LATS2_TPM_FILE = (
    DATA_DIR / "geo_downloads" / "GSE114987"
    / "GSE114987_norm_counts_TPM_GRCh38.p13_NCBI.tsv"
)
RARRES1_TPM_FILE = (
    DATA_DIR / "geo_downloads" / "GSE151484"
    / "GSE151484_norm_counts_TPM_GRCh38.p13_NCBI.tsv"
)
RARRES1_OE_NORM = (
    PROJECT_ROOT / "models" / "podocyte" / "normalized_counts"
    / "GSE151484_RARRES1_OE_normalized_counts.csv"
)

# GPR124 featureCounts (raw counts + Length)
GPR124_FC_FILE = (
    DATA_DIR / "geo_downloads" / "GSE280773" / "featureCounts_deseq2.txt"
)


def make_unique(names: pd.Series) -> pd.Series:
    """Mimic R's make.unique: 1st kept as-is, duplicates get .1, .2, ..."""
    seen: dict[str, int] = {}
    out: list[str] = []
    for name in names:
        if name in seen:
            seen[name] += 1
            out.append(f"{name}.{seen[name]}")
        else:
            seen[name] = 0
            out.append(name)
    return pd.Series(out, index=names.index)


def map_to_hgnc(
    matrix: pd.DataFrame,
    annot: pd.DataFrame,
    id_col: str,
    symbol_col: str,
) -> pd.DataFrame:
    """Attach HGNC symbols, fall back to original ID, dedupe with .1/.2."""
    df = matrix.copy()
    df.index = df.index.astype(str)
    annot = annot.copy()
    annot[id_col] = annot[id_col].astype(str)
    sym_lookup = dict(zip(annot[id_col], annot[symbol_col].fillna("")))

    symbols = pd.Series(
        [sym_lookup.get(idx, "") or idx for idx in df.index],
        index=df.index,
    )
    symbols = symbols.replace("", pd.NA).fillna(pd.Series(df.index, index=df.index))
    df.insert(0, "Gene", make_unique(symbols).values)
    return df.set_index("Gene")


def compute_parcc_tpm() -> pd.DataFrame:
    """Read per-sample RSEM TPM column, keyed by ENSG, then map to HGNC."""
    pieces = []
    for sample, fname in PARCC_SAMPLES.items():
        path = RSEM_DIR / fname
        rsem = pd.read_csv(path, sep="\t", usecols=["gene_id", "TPM"])
        rsem = rsem.rename(columns={"TPM": sample}).set_index("gene_id")
        pieces.append(rsem)
    matrix = pd.concat(pieces, axis=1, join="outer").fillna(0.0)

    annot = pd.read_csv(
        PARCC_ANNOT, sep="\t", usecols=["ensembl_gene_id", "hgnc_symbol"]
    )
    return map_to_hgnc(matrix, annot, "ensembl_gene_id", "hgnc_symbol")


def compute_geo_tpm(
    tpm_file: Path,
    sample_subset: list[str] | None = None,
) -> pd.DataFrame:
    """Load GEO TPM tsv (NCBI GeneIDs), optionally subset columns, map to HGNC."""
    tpm = pd.read_csv(tpm_file, sep="\t")
    first_col = str(tpm.columns[0])
    tpm = tpm.rename(columns={first_col: "GeneID"}).set_index("GeneID")
    if sample_subset is not None:
        missing = [s for s in sample_subset if s not in tpm.columns]
        if missing:
            raise ValueError(f"Missing samples in {tpm_file.name}: {missing}")
        tpm = pd.DataFrame(tpm[sample_subset])

    annot = pd.read_csv(NCBI_ANNOT, sep="\t").rename(
        columns={"raw_id": "GeneID", "symbol": "hgnc_symbol"}
    )
    return map_to_hgnc(tpm, annot, "GeneID", "hgnc_symbol")


def compute_gpr124_tpm() -> pd.DataFrame:
    """Compute TPM from featureCounts raw counts + Length column."""
    fc = pd.read_csv(GPR124_FC_FILE, sep="\t", comment="#")
    bam_cols = [c for c in fc.columns if c.endswith(".markdup.sorted.bam")]
    sample_names = [
        c.split("/hisat2/")[-1].replace(".markdup.sorted.bam", "")
        for c in bam_cols
    ]

    counts = fc[bam_cols].to_numpy(dtype=float)
    length_kb = fc["Length"].to_numpy(dtype=float) / 1000.0
    rate = counts / length_kb[:, None]                     # genes x samples
    scaling = rate.sum(axis=0, keepdims=True)              # 1 x samples
    scaling[scaling == 0] = 1.0
    tpm = rate / scaling * 1e6

    tpm_df = pd.DataFrame(tpm, columns=sample_names, index=fc["Geneid"].tolist())
    tpm_df.index = pd.Index(make_unique(tpm_df.index.to_series()).values)
    tpm_df.index.name = "Gene"
    return tpm_df


def main() -> None:
    # 1. PARCC
    parcc = compute_parcc_tpm()
    out = TPM_OUT_DIR / "NGS21-103_PARCC_tpm.csv"
    parcc.to_csv(out)
    print(f"[PARCC]    {parcc.shape[0]} genes x {parcc.shape[1]} samples -> {out}")

    # 2. LATS2 (GSE114987) — use entire TPM matrix as-is
    lats2 = compute_geo_tpm(LATS2_TPM_FILE)
    out = TPM_OUT_DIR / "GSE114987_LATS2_tpm.csv"
    lats2.to_csv(out)
    print(f"[LATS2]    {lats2.shape[0]} genes x {lats2.shape[1]} samples -> {out}")

    # 3. RARRES1_OE (GSE151484) — subset to OE samples (read GSM IDs from
    #    the existing R-side normalized-counts CSV header).
    oe_header = pd.read_csv(RARRES1_OE_NORM, nrows=0)
    oe_samples = [c for c in oe_header.columns if c != "Gene"]
    rarres1 = compute_geo_tpm(RARRES1_TPM_FILE, sample_subset=oe_samples)
    out = TPM_OUT_DIR / "GSE151484_RARRES1_OE_tpm.csv"
    rarres1.to_csv(out)
    print(
        f"[RARRES1]  {rarres1.shape[0]} genes x {rarres1.shape[1]} samples -> {out}"
    )

    # 4. GPR124 (GSE280773) — TPM computed from featureCounts
    gpr124 = compute_gpr124_tpm()
    out = TPM_OUT_DIR / "GSE280773_GPR124_tpm.csv"
    gpr124.to_csv(out)
    print(
        f"[GPR124]   {gpr124.shape[0]} genes x {gpr124.shape[1]} samples -> {out}"
    )

    # quick sanity: TPM column sums should be close to 1e6 per sample.
    for label, df in [("PARCC", parcc), ("LATS2", lats2), ("RARRES1_OE", rarres1),
                      ("GPR124", gpr124)]:
        col_sums = df.select_dtypes(include=[np.number]).sum(axis=0)
        print(f"  {label} per-sample TPM sums: "
              f"min={col_sums.min():.0f}  max={col_sums.max():.0f}")


if __name__ == "__main__":
    main()
