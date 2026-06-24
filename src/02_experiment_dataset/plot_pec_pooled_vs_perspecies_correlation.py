#!/usr/bin/env python
"""Compare pooled vs within-species Spearman correlation for PEC data.

Shows that pooling mouse + rat samples inflates correlations via the species
axis (PC1=58%), producing artificial negative correlations from cross-species
expression differences.

Usage:
    python plot_pec_pooled_vs_perspecies_correlation.py

Output:
    data/pec_data/qc/pooled_vs_perspecies_correlation.png
"""

import pandas as pd
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
PEC_RAW = PROJECT_ROOT / "data" / "pec_data" / "raw_counts_split"
OUT_DIR = PROJECT_ROOT / "data" / "pec_data" / "qc"
OUT_DIR.mkdir(parents=True, exist_ok=True)

META_ROWS = {'annotation', 'perturbed', 'perturbation', 'cell_line', 'sigid'}
N_PAIRS = 5000
SEED = 42


def load_counts(path):
    df = pd.read_csv(path, index_col=0)
    df = df.loc[~df.index.isin(META_ROWS)].apply(pd.to_numeric, errors='coerce')
    return df[df.sum(axis=1) > 0]


def random_spearman(df, n_pairs, genes, seed):
    rng = np.random.default_rng(seed)
    rhos = []
    for _ in range(n_pairs):
        g1, g2 = rng.choice(genes, 2, replace=False)
        x = df.loc[g1].values.astype(float)
        y = df.loc[g2].values.astype(float)
        r, _ = stats.spearmanr(x, y)
        if not np.isnan(r):
            rhos.append(r)
    return np.array(rhos)


def main():
    mouse = load_counts(PEC_RAW / "NGS23-014_PEC_EGFR_OE.csv")
    rat = load_counts(PEC_RAW / "Rat_PEC_TGFB1_OE.csv")

    common = sorted(set(mouse.index) & set(rat.index))
    pooled = pd.concat([mouse.loc[common], rat.loc[common]], axis=1)

    print(f"Mouse: {mouse.shape[0]} genes x {mouse.shape[1]} samples")
    print(f"Rat: {rat.shape[0]} genes x {rat.shape[1]} samples")
    print(f"Common: {len(common)} genes, Pooled: {pooled.shape}")

    rhos_pooled = random_spearman(pooled, N_PAIRS, common, SEED)
    rhos_mouse = random_spearman(mouse.loc[common], N_PAIRS, common, SEED)
    rhos_rat = random_spearman(rat.loc[common], N_PAIRS, common, SEED)

    for label, data in [("Pooled", rhos_pooled), ("Mouse", rhos_mouse), ("Rat", rhos_rat)]:
        print(f"{label:8s}: n={len(data)}, mean |rho|={np.abs(data).mean():.3f}, "
              f"|rho|>0.15: {(np.abs(data)>0.15).mean()*100:.1f}%")

    fig, axes = plt.subplots(1, 3, figsize=(18, 5), sharey=True)

    panels = [
        (axes[0], rhos_pooled, "Pooled across species\n(16 samples)", '#c0392b'),
        (axes[1], rhos_mouse, "Within mouse EGFR_OE\n(6 samples)", '#2980b9'),
        (axes[2], rhos_rat, "Within rat TGFB1_OE\n(10 samples)", '#e67e22'),
    ]

    for ax, data, title, color in panels:
        ax.hist(data, bins=50, color=color, alpha=0.75, edgecolor='white', linewidth=0.5)
        ax.axvline(0, color='black', linestyle='--', linewidth=0.8)
        ax.axvline(0.15, color='gray', linestyle=':', linewidth=1)
        ax.axvline(-0.15, color='gray', linestyle=':', linewidth=1)
        ax.set_title(title, fontsize=12, fontweight='bold')
        ax.set_xlabel('Spearman ρ', fontsize=11)
        pct = (np.abs(data) > 0.15).mean() * 100
        mean_abs = np.abs(data).mean()
        ax.text(0.95, 0.95, f'mean |ρ| = {mean_abs:.3f}\n{pct:.0f}% pass |ρ|>0.15',
                transform=ax.transAxes, ha='right', va='top', fontsize=10,
                bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.8))

    axes[0].set_ylabel(f'Gene pairs ({N_PAIRS:,} random)', fontsize=11)

    fig.suptitle(
        'PEC: Pooled vs within-species Spearman correlation of random gene pairs\n'
        'Pooling inflates correlation via the species axis (PC1 = 58%)',
        fontsize=13, fontweight='bold', y=1.03)

    plt.tight_layout()
    out_path = OUT_DIR / "pooled_vs_perspecies_correlation.png"
    plt.savefig(out_path, dpi=200, bbox_inches='tight')
    print(f"\nSaved to {out_path}")


if __name__ == "__main__":
    main()
