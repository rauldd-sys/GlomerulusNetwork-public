#!/usr/bin/env python3
"""Barplots per experiment: genes in → DEGs out, before/after filter, raw vs combatseq."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np

DATA_DIR = Path("/projects/mending/Raul/GlomerulusNetwork/data/podocyte_data")
df = pd.read_csv(DATA_DIR / "binarization_gene_counts_table.csv")

EXPERIMENTS = ["VASN_KD", "LATS2_OE", "RARRES1_OE", "GPR124_OE"]

# 4 conditions per experiment
CONDITIONS = [
    ("raw", "no_filter", "Raw (no filter)", "#d62728"),
    ("raw", "filtered", "Raw (filtered)", "#ff9896"),
    ("combatseq", "no_filter", "ComBat-seq (no filter)", "#ff7f0e"),
    ("combatseq", "filtered", "ComBat-seq (filtered)", "#2ca02c"),
]


def plot_genes_and_degs(threshold: float, out_path: Path):
    fig, axes = plt.subplots(2, 4, figsize=(20, 10))

    for col, exp in enumerate(EXPERIMENTS):
        sub = df[(df["experiment"] == exp) & (df["threshold"] == threshold)]

        # Top row: genes input to binarization
        ax_top = axes[0, col]
        vals = []
        colors = []
        labels_short = []
        for source, filt, label, color in CONDITIONS:
            row = sub[(sub["source"] == source) & (sub["filter"] == filt)]
            if not row.empty:
                vals.append(row.iloc[0]["genes_input"])
                colors.append(color)
                labels_short.append(label.split("(")[1].rstrip(")") if "(" in label else label)

        bars = ax_top.bar(range(len(vals)), vals, color=colors, edgecolor="white", width=0.7)
        for bar, val in zip(bars, vals):
            ax_top.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 500,
                        f"{val:,}", ha="center", va="bottom", fontsize=9, fontweight="bold")
        ax_top.set_title(exp, fontsize=13, fontweight="bold")
        if col == 0:
            ax_top.set_ylabel("Genes input to binarization", fontsize=11)
        ax_top.set_xticks([])
        ax_top.set_ylim(0, 100000)
        ax_top.grid(True, axis="y", alpha=0.3)

        # Bottom row: treated DEGs after collapse
        ax_bot = axes[1, col]
        vals_det = []
        vals_up = []
        vals_down = []
        for source, filt, label, color in CONDITIONS:
            row = sub[(sub["source"] == source) & (sub["filter"] == filt)]
            if not row.empty:
                vals_det.append(row.iloc[0]["treat_det"])
                vals_up.append(row.iloc[0]["treat_up"])
                vals_down.append(row.iloc[0]["treat_down"])

        x = np.arange(len(vals_det))
        bars_down = ax_bot.bar(x, vals_down, color=colors, edgecolor="white",
                               width=0.7, alpha=0.7)
        bars_up = ax_bot.bar(x, vals_up, bottom=vals_down, color=colors,
                             edgecolor="white", width=0.7, alpha=1.0)
        for i, (det, bar) in enumerate(zip(vals_det, bars_up)):
            ax_bot.text(bar.get_x() + bar.get_width() / 2,
                        vals_down[i] + vals_up[i] + 200,
                        f"{det:,}", ha="center", va="bottom", fontsize=9, fontweight="bold")
        if col == 0:
            ax_bot.set_ylabel("Treated DEGs (up + down)", fontsize=11)
        ax_bot.set_xticks(x)
        ax_bot.set_xticklabels(["Raw\nno filt", "Raw\nfiltered",
                                 "CS\nno filt", "CS\nfiltered"],
                                fontsize=8)
        ax_bot.grid(True, axis="y", alpha=0.3)

    # Legend
    from matplotlib.patches import Patch
    legend_elements = [Patch(facecolor=c, label=l) for _, _, l, c in CONDITIONS]
    fig.legend(handles=legend_elements, loc="upper center", ncol=4, fontsize=10,
               bbox_to_anchor=(0.5, 0.98))

    fig.suptitle(f"Per-experiment binarization at ζ={threshold}\n"
                 f"Top: genes input | Bottom: treated DEGs after majority-vote collapse\n"
                 f"(lighter = down-regulated, darker = up-regulated)",
                 fontsize=14, fontweight="bold", y=1.04)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"Saved: {out_path}")
    plt.close(fig)


def plot_summary_table(out_path: Path):
    """Simple summary barplot at all 4 thresholds for combatseq only."""
    fig, axes = plt.subplots(2, 2, figsize=(16, 12))

    thresholds = [0.01, 0.025, 0.05, 0.10]

    for ax, t in zip(axes.flat, thresholds):
        sub = df[(df["threshold"] == t) & (df["source"] == "combatseq")]

        x = np.arange(len(EXPERIMENTS))
        width = 0.35

        # No filter
        nf = sub[sub["filter"] == "no_filter"].set_index("experiment")
        filt = sub[sub["filter"] == "filtered"].set_index("experiment")

        vals_nf = [nf.loc[e, "treat_det"] for e in EXPERIMENTS]
        vals_f = [filt.loc[e, "treat_det"] for e in EXPERIMENTS]
        genes_nf = [nf.loc[e, "genes_input"] for e in EXPERIMENTS]
        genes_f = [filt.loc[e, "genes_input"] for e in EXPERIMENTS]

        bars1 = ax.bar(x - width/2, vals_nf, width, label="No filter",
                       color="#ff7f0e", alpha=0.85, edgecolor="white")
        bars2 = ax.bar(x + width/2, vals_f, width, label="Filtered",
                       color="#2ca02c", alpha=0.85, edgecolor="white")

        for bar, val, gin in zip(bars1, vals_nf, genes_nf):
            ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 200,
                    f"{val:,}\n({gin:,}g)", ha="center", va="bottom", fontsize=7)
        for bar, val, gin in zip(bars2, vals_f, genes_f):
            ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 200,
                    f"{val:,}\n({gin:,}g)", ha="center", va="bottom", fontsize=7)

        ax.set_xticks(x)
        ax.set_xticklabels(EXPERIMENTS, fontsize=10)
        ax.set_ylabel("Treated DEGs", fontsize=11)
        ax.set_title(f"ζ = {t}", fontsize=13, fontweight="bold")
        ax.legend(fontsize=9)
        ax.grid(True, axis="y", alpha=0.3)

    fig.suptitle("ComBat-seq per-experiment binarization: filter effect\n"
                 "Numbers show DEG count and (genes input)",
                 fontsize=14, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"Saved: {out_path}")
    plt.close(fig)


if __name__ == "__main__":
    for t in [0.01, 0.025, 0.05, 0.10]:
        plot_genes_and_degs(t, DATA_DIR / f"filter_barplot_t{str(t).replace('.','')}.png")
    plot_summary_table(DATA_DIR / "filter_combatseq_summary.png")
