#!/usr/bin/env python
"""Build the common gene list across all 5 podocyte experiments."""

import pandas as pd
from pathlib import Path

COUNTS_DIR = Path("/Users/raulduran/Documents/M2_GENIOMHE/stage_IBENS/GlomerulusNetwork/data/podocyte_data/normalized_counts")

FILES = {
    "VASN_KD": "NGS21-103_PARCC_normalized_counts.csv",
    "LATS2_OE": "GSE114987_LATS2_normalized_counts.csv",
    "RARRES1_OE": "GSE151484_RARRES1_OE_normalized_counts.csv",
    "RARRES1_KD": "GSE151484_RARRES1_KD_vehicle_normalized_counts.csv",
    "GPR124_OE": "GSE280773_GPR124_normalized_counts.csv",
}

gene_sets = {}
for name, fname in FILES.items():
    idx = pd.read_csv(COUNTS_DIR / fname, index_col=0, usecols=[0]).index
    gene_sets[name] = set(idx)
    print(f"{name}: {len(idx)} genes")

common = sorted(set.intersection(*gene_sets.values()))
print(f"\nCommon across all 5: {len(common)} genes")

out_path = Path(__file__).parent / "common_genelist.txt"
with open(out_path, "w") as f:
    f.write("\n".join(common) + "\n")
print(f"Saved to {out_path}")
