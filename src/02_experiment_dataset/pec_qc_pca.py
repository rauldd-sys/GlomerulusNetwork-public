#!/usr/bin/env python3
"""PEC sample QC / PCA gate.

PCA of all 16 PEC samples in shared human-ortholog (HGNC) space, on the
existing intersection baseline matrix (mouse + rat, 2,003 genes). This is the
gate decision for cross-species ComBat-seq: if PC1 is dominated by species,
batch=species correction is justified; if condition separates cleanly without
it, pooling correction is unnecessary.

Usage:
    uv run python pec_qc_pca.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

PROJECT_ROOT = Path(__file__).resolve().parents[2]
COUNTS = (PROJECT_ROOT / "data" / "PEC" / "DESeq2_normalized_counts"
          / "combined_human_baseline_normalized_counts.csv")
OUT_DIR = PROJECT_ROOT / "data" / "pec_data" / "qc"


# sample column -> (species, condition)
def classify(sample: str) -> tuple[str, str]:
    if sample.startswith("DMSO"):
        return "Mouse", "Control"
    if sample.startswith("EGFR"):
        return "Mouse", "Treated"
    if sample.startswith("BL_48"):
        return "Rat", "Control"
    if sample.startswith("TGFb_48"):
        return "Rat", "Treated"
    raise ValueError(f"Unrecognized sample: {sample}")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(COUNTS, index_col=0)
    samples = list(df.columns)
    species = [classify(s)[0] for s in samples]
    condition = [classify(s)[1] for s in samples]

    # log2(x+1), keep variable genes, standardize per gene, PCA on samples
    X = np.log2(df.values.T + 1.0)            # samples x genes
    keep = X.std(axis=0) > 0
    X = X[:, keep]
    X = StandardScaler().fit_transform(X)
    pca = PCA(n_components=min(10, X.shape[0]))
    pcs = pca.fit_transform(X)
    var = pca.explained_variance_ratio_ * 100

    print(f"Samples: {len(samples)}  Genes (variable): {keep.sum()}")
    print("Explained variance (%):", np.round(var[:5], 1))

    # PC scores table
    scores = pd.DataFrame(
        pcs[:, :5], index=samples,
        columns=[f"PC{i+1}" for i in range(5)]
    )
    scores.insert(0, "species", species)
    scores.insert(1, "condition", condition)
    scores.to_csv(OUT_DIR / "pec_pca_scores.csv")

    # Two-panel plot: colour by species, colour by condition
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))
    for ax, groups, title in (
        (axes[0], species, "by species"),
        (axes[1], condition, "by condition"),
    ):
        for g in sorted(set(groups)):
            idx = [i for i, v in enumerate(groups) if v == g]
            ax.scatter(pcs[idx, 0], pcs[idx, 1], s=90, label=g, alpha=0.85,
                       edgecolor="k", linewidth=0.4)
        ax.set_xlabel(f"PC1 ({var[0]:.1f}%)")
        ax.set_ylabel(f"PC2 ({var[1]:.1f}%)")
        ax.set_title(f"PEC PCA — {title}")
        ax.legend()
    fig.suptitle(
        "PEC samples, human-ortholog intersection (2,003 genes, 16 samples)",
        y=1.02,
    )
    fig.tight_layout()
    out_png = OUT_DIR / "pec_pca.png"
    fig.savefig(out_png, dpi=150, bbox_inches="tight")
    print(f"Wrote: {out_png}")
    print(f"Wrote: {OUT_DIR / 'pec_pca_scores.csv'}")

    # Gate summary: is PC1 driven by species?
    pc1 = pcs[:, 0]
    mouse_pc1 = np.mean([pc1[i] for i in range(len(samples)) if species[i] == "Mouse"])
    rat_pc1 = np.mean([pc1[i] for i in range(len(samples)) if species[i] == "Rat"])
    print(f"\nGATE: PC1 mean Mouse={mouse_pc1:.1f} Rat={rat_pc1:.1f} "
          f"(PC1={var[0]:.1f}% of variance).")
    print("If PC1 separates species and dominates variance => ComBat-seq batch=species is justified.")


if __name__ == "__main__":
    main()
