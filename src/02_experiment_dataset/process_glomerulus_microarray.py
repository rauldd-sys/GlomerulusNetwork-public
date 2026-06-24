#!/usr/bin/env python
"""Process glomerulus microarray datasets: Entrez → HGNC mapping + NORDic format.

Maps Entrez Gene IDs to HGNC symbols using the pre-computed mapping from
org.Hs.eg.db (entrez_to_hgnc_map.csv), aggregates duplicates by mean,
and exports NORDic-format per-experiment files.

Input datasets:
  - GSE104948 GPL22945: FSGS (10) vs TN (3), 12,074 genes
  - GSE104948 GPL24120: FSGS (8) vs TN (2), 12,074 genes
  - GSE104066: FSGS (48) vs LD (6), 23,653 genes

Output:
  - glomerulus_data/raw_counts_split/*.csv (NORDic format with metadata rows)
  - glomerulus_data/deseq2_results/*.csv (placeholder — limma results TBD)

Usage:
    python process_glomerulus_microarray.py
"""

import pandas as pd
import numpy as np
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
GLOM_DIR = PROJECT_ROOT / "data" / "glomerulus_data"
GEO_DIR = GLOM_DIR / "geo_downloads"
OUT_DIR = GLOM_DIR / "raw_counts_split"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Load Entrez → HGNC mapping
mapping = pd.read_csv(GLOM_DIR / "entrez_to_hgnc_map.csv")
entrez_to_hgnc = dict(zip(mapping["EntrezGeneID"].astype(str), mapping["HGNC"]))
print(f"Entrez→HGNC mapping: {len(entrez_to_hgnc)} entries, {sum(v is not None and not pd.isna(v) for v in entrez_to_hgnc.values())} mapped")

datasets = [
    {
        "name": "GSE104948_GPL22945_FSGS",
        "path": GEO_DIR / "GSE104948" / "GSE104948_GPL22945_FSGS_vs_LD.csv",
        "ctrl_prefix": ["H7-Glom-LD"],
        "treated_prefix": ["H7-Glom-FSGS"],
        "perturbed": "FSGS",
        "perturbation": "OE",
        "cell_line": "GlomERCB1",
        "sigid": "GSE104948_GPL22945",
    },
    {
        "name": "GSE104948_GPL24120_FSGS",
        "path": GEO_DIR / "GSE104948" / "GSE104948_GPL24120_FSGS_vs_LD.csv",
        "ctrl_prefix": ["H5-Glom-LD"],
        "treated_prefix": ["H5-Glom-FSGS"],
        "perturbed": "FSGS",
        "perturbation": "OE",
        "cell_line": "GlomERCB2",
        "sigid": "GSE104948_GPL24120",
    },
    {
        "name": "GSE104066_NEPTUNE_FSGS",
        "path": GEO_DIR / "GSE104066" / "GSE104066_FSGS_vs_LD_clean.csv",
        "ctrl_prefix": ["LD"],
        "treated_prefix": ["FSGS"],
        "perturbed": "FSGS",
        "perturbation": "OE",
        "cell_line": "GlomNEPTUNE",
        "sigid": "GSE104066_NEPTUNE",
    },
]

for ds in datasets:
    print(f"\n{'='*60}")
    print(f"  {ds['name']}")
    print(f"{'='*60}")

    df = pd.read_csv(ds["path"], index_col=0)
    print(f"Input: {df.shape[0]} genes x {df.shape[1]} samples")

    # Map Entrez → HGNC (strip _at suffix from Affymetrix probe IDs if present)
    df.index = df.index.astype(str)
    clean_ids = [eid.replace("_at", "") for eid in df.index]
    hgnc_symbols = [entrez_to_hgnc.get(eid) for eid in clean_ids]
    mapped = sum(1 for s in hgnc_symbols if s is not None and not pd.isna(s))
    print(f"Mapped to HGNC: {mapped} / {len(df)} ({mapped/len(df)*100:.1f}%)")

    # Drop unmapped, aggregate duplicates by mean
    df["HGNC"] = hgnc_symbols
    df = df.dropna(subset=["HGNC"])
    df = df.groupby("HGNC").mean()
    print(f"After aggregation: {len(df)} unique HGNC genes")

    # Identify ctrl vs treated (handle list of prefixes)
    ctrl_prefixes = ds["ctrl_prefix"] if isinstance(ds["ctrl_prefix"], list) else [ds["ctrl_prefix"]]
    treated_prefixes = ds["treated_prefix"] if isinstance(ds["treated_prefix"], list) else [ds["treated_prefix"]]
    ctrl_cols = [c for c in df.columns if any(p in c for p in ctrl_prefixes)]
    treated_cols = [c for c in df.columns if any(p in c for p in treated_prefixes)]
    print(f"Control: {len(ctrl_cols)} samples")
    print(f"Treated: {len(treated_cols)} samples")

    # Build NORDic metadata rows
    all_cols = ctrl_cols + treated_cols
    meta_rows = pd.DataFrame(index=["annotation", "perturbed", "perturbation", "cell_line", "sigid"])
    for col in ctrl_cols:
        meta_rows[col] = ["1", "None", "None", ds["cell_line"], col]
    for col in treated_cols:
        meta_rows[col] = ["2", ds["perturbed"], ds["perturbation"], ds["cell_line"], col]

    # Combine metadata + expression data
    expr = df[all_cols]
    expr.index.name = "Gene"
    meta_rows.index.name = "Gene"
    output = pd.concat([meta_rows, expr])

    # Save
    out_path = OUT_DIR / f"{ds['name']}.csv"
    output.to_csv(out_path)
    print(f"Saved: {out_path}")
    print(f"  {len(expr)} genes + 5 metadata rows = {len(output)} rows")
    print(f"  {len(ctrl_cols)} ctrl + {len(treated_cols)} treated = {len(all_cols)} samples")

print(f"\n{'='*60}")
print(f"All microarray datasets processed!")
print(f"Output directory: {OUT_DIR}")
print(f"Files: {list(OUT_DIR.glob('GSE*.csv'))}")
