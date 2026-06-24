#!/usr/bin/env python3
"""PCA of the UQ+ComBat normalized counts for podocyte and PEC.

Visualizes the matrix that feeds the UQ->log2(pseudo)->ComBat->Pearson PKN
(produced by norm_pipeline/uq_combat_normalize.R). The values are already on the
log2/ComBat scale, so no extra log transform is applied — just per-gene z-scoring
(StandardScaler), matching pec_qc_pca.py.

Colour = experiment; marker shape = control (o) vs perturbed (^). One panel per
cell type.

Usage:
    PYTHONPATH=$(pwd)/src .venv/bin/python \\
        src/02_experiment_dataset/pca/pca_uq_combat.py
"""

from __future__ import annotations

import importlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

PROJECT_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

OUT_DIR = PROJECT_ROOT / "src" / "02_experiment_dataset" / "pca" / "plots"

# (config module, combined UQ+ComBat matrix, panel title)
CELLS = [
    ("glomerulus.configs.podocyte",
     PROJECT_ROOT / "data" / "podocyte_data" / "uq_combat_counts" / "combined_counts_matrix.csv",
     "Podocyte"),
    ("glomerulus.configs.pec",
     PROJECT_ROOT / "data" / "pec_data" / "uq_combat_counts" / "combined_counts_matrix.csv",
     "PEC"),
]

CTRL_MARKER, PERT_MARKER = "o", "^"


def sample_metadata(cfg_mod) -> dict[str, tuple[str, str]]:
    """sample column -> (experiment label, 'Control'|'Perturbed')."""
    meta: dict[str, tuple[str, str]] = {}
    for exp_name, cfg in cfg_mod.EXPERIMENTS.items():
        for s in cfg["controls"]:
            meta[s] = (exp_name, "Control")
        for s in cfg["treated"]:
            meta[s] = (exp_name, "Perturbed")
    return meta


def run_pca(matrix_path: Path, cfg_mod):
    df = pd.read_csv(matrix_path, index_col=0).apply(pd.to_numeric, errors="coerce")
    meta = sample_metadata(cfg_mod)
    samples = [s for s in df.columns if s in meta]      # order = matrix column order
    df = df[samples].dropna(how="any")

    # Already log2/ComBat scale: only drop constant genes + per-gene z-score.
    X = df.values.T                                     # samples x genes
    X = X[:, X.std(axis=0) > 0]
    X = StandardScaler().fit_transform(X)
    pca = PCA(n_components=min(5, X.shape[0]))
    pcs = pca.fit_transform(X)
    var = pca.explained_variance_ratio_ * 100

    exps = [meta[s][0] for s in samples]
    conds = [meta[s][1] for s in samples]
    return samples, exps, conds, pcs, var, df.shape[0]


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, len(CELLS), figsize=(7 * len(CELLS), 6))
    if len(CELLS) == 1:
        axes = [axes]

    all_scores = []
    for ax, (mod_name, matrix_path, title) in zip(axes, CELLS):
        cfg_mod = importlib.import_module(mod_name)
        samples, exps, conds, pcs, var, n_genes = run_pca(matrix_path, cfg_mod)

        uniq_exps = list(dict.fromkeys(exps))           # preserve config order
        cmap = plt.get_cmap("tab10")
        colors = {e: cmap(i % 10) for i, e in enumerate(uniq_exps)}

        for e in uniq_exps:
            for cond, marker in (("Control", CTRL_MARKER), ("Perturbed", PERT_MARKER)):
                idx = [i for i in range(len(samples)) if exps[i] == e and conds[i] == cond]
                if not idx:
                    continue
                ax.scatter(pcs[idx, 0], pcs[idx, 1], s=110, marker=marker,
                           color=colors[e], alpha=0.85, edgecolor="k", linewidth=0.5)

        ax.set_xlabel(f"PC1 ({var[0]:.1f}%)")
        ax.set_ylabel(f"PC2 ({var[1]:.1f}%)")
        ax.set_title(f"{title} — UQ+ComBat ({len(samples)} samples, {n_genes} genes)")
        ax.axhline(0, color="grey", lw=0.5, alpha=0.4)
        ax.axvline(0, color="grey", lw=0.5, alpha=0.4)

        # Two legends: experiment (colour) + condition (shape).
        exp_handles = [Line2D([0], [0], marker="s", color="w", markerfacecolor=colors[e],
                              markeredgecolor="k", markersize=10, label=e) for e in uniq_exps]
        cond_handles = [
            Line2D([0], [0], marker=CTRL_MARKER, color="w", markerfacecolor="grey",
                   markeredgecolor="k", markersize=10, label="Control"),
            Line2D([0], [0], marker=PERT_MARKER, color="w", markerfacecolor="grey",
                   markeredgecolor="k", markersize=10, label="Perturbed"),
        ]
        leg1 = ax.legend(handles=exp_handles, title="Experiment", loc="upper left",
                         fontsize=9, framealpha=0.9)
        ax.add_artist(leg1)
        ax.legend(handles=cond_handles, title="Condition", loc="lower right",
                  fontsize=9, framealpha=0.9)

        sc = pd.DataFrame(pcs[:, :min(5, pcs.shape[1])], index=samples,
                          columns=[f"PC{i+1}" for i in range(min(5, pcs.shape[1]))])
        sc.insert(0, "cell", title)
        sc.insert(1, "experiment", exps)
        sc.insert(2, "condition", conds)
        all_scores.append(sc)
        print(f"{title}: {len(samples)} samples, {n_genes} genes; "
              f"PC1={var[0]:.1f}% PC2={var[1]:.1f}% PC3={var[2]:.1f}%")

    fig.suptitle("PCA of UQ+ComBat normalized counts (per-gene z-scored)", y=1.02, fontsize=13)
    fig.tight_layout()
    out_png = OUT_DIR / "pca_uq_combat_pod_pec.png"
    fig.savefig(out_png, dpi=150, bbox_inches="tight")
    pd.concat(all_scores).to_csv(OUT_DIR / "pca_uq_combat_scores.csv")
    print(f"Wrote: {out_png}")
    print(f"Wrote: {OUT_DIR / 'pca_uq_combat_scores.csv'}")


if __name__ == "__main__":
    main()
