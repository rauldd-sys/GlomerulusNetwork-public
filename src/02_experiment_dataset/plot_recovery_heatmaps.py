#!/usr/bin/env python3
"""Compact heatmaps: recovery & agreement vs DESeq2, all filters × experiments."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

DATA_DIR = Path("/projects/mending/Raul/GlomerulusNetwork/data/podocyte_data")
OUT_DIR = DATA_DIR / "heatmap_filter_test"
results = pd.read_csv(OUT_DIR / "deseq2_recovery_full_comparison.csv")

EXPERIMENTS = ["VASN_KD", "LATS2_OE", "RARRES1_OE", "GPR124_OE"]

FILTER_LABELS = {
    "no_filter": "No filter",
    "allzero": "All-zero filter",
}


def rename_filter(f):
    if f in FILTER_LABELS:
        return FILTER_LABELS[f]
    if f.startswith("knee="):
        return f"Indep. thresh. ({f})"
    return f


def make_heatmap(source: str, metric: str, title: str, out_path: Path,
                 cmap: str, vmin: float, vmax: float):
    sub = results[results["source"] == source].copy()
    sub["filter_label"] = sub["filter"].apply(rename_filter)

    bt = sorted(sub["bin_threshold"].unique())
    n_bt = len(bt)

    # Build row labels: experiment × filter (stacked)
    row_labels = []
    row_data = []
    exp_boundaries = []
    pos = 0
    for exp in EXPERIMENTS:
        exp_sub = sub[sub["experiment"] == exp]
        n_deseq = exp_sub["n_deseq"].iloc[0]
        filters = sorted(exp_sub["filter"].unique(), key=lambda x: (
            0 if x == "no_filter" else 1 if x == "allzero" else 2
        ))
        for filt in filters:
            filt_sub = exp_sub[exp_sub["filter"] == filt].sort_values("bin_threshold")
            vals = filt_sub[metric].values
            row_data.append(vals)
            row_labels.append(f"{rename_filter(filt)}")
            pos += 1
        exp_boundaries.append((pos, f"{exp} (DESeq2={n_deseq})"))

    grid = np.array(row_data)
    n_rows = grid.shape[0]

    fig_h = max(5, n_rows * 0.55 + 2.5)
    fig_w = max(12, n_bt * 0.8 + 4)
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))

    im = ax.imshow(grid, aspect="auto", cmap=cmap, vmin=vmin, vmax=vmax,
                   interpolation="nearest")

    # Cell text
    for i in range(n_rows):
        for j in range(n_bt):
            v = grid[i, j]
            if np.isnan(v):
                txt = ""
            else:
                txt = f"{v:.2f}"
            color = "white" if (not np.isnan(v) and v < (vmin + vmax) / 2) else "black"
            ax.text(j, i, txt, ha="center", va="center",
                    fontsize=8, fontweight="bold", color=color)

    # X-axis
    ax.set_xticks(range(n_bt))
    ax.set_xticklabels([f"{t:.3g}" for t in bt], fontsize=9, rotation=45)
    ax.set_xlabel("Binarization threshold (ζ)", fontsize=11)

    # Y-axis: experiment + filter as combined labels
    combined_labels = []
    prev = 0
    for boundary, exp_label in exp_boundaries:
        exp_short = exp_label.split(" (")[0]
        deseq_info = exp_label.split("(")[1].rstrip(")") if "(" in exp_label else ""
        for r in range(prev, boundary):
            combined_labels.append(f"{exp_short} — {row_labels[r]}")
        if boundary < n_rows:
            ax.axhline(boundary - 0.5, color="white", linewidth=2.5)
        prev = boundary

    ax.set_yticks(range(n_rows))
    ax.set_yticklabels(combined_labels, fontsize=8)

    # DESeq2 count annotations on the right
    prev = 0
    for boundary, exp_label in exp_boundaries:
        mid = (prev + boundary - 1) / 2
        deseq_info = ""
        if "(" in exp_label:
            deseq_info = "(" + exp_label.split("(")[1]
        ax.annotate(deseq_info, xy=(1.02, mid), xycoords=("axes fraction", "data"),
                    ha="left", va="center", fontsize=8, fontstyle="italic",
                    color="#555555")
        prev = boundary

    fig.colorbar(im, ax=ax, shrink=0.7, pad=0.02,
                 label=metric.replace("_", " ").title())

    ax.set_title(title, fontsize=13, fontweight="bold", pad=12)
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"Saved: {out_path}")
    plt.close(fig)


if __name__ == "__main__":
    make_heatmap(
        "combatseq", "recovery",
        "Recovery vs DESeq2 — ComBat-seq counts\n"
        "(Independent threshold = adaptive L-method knee per experiment)",
        OUT_DIR / "heatmap_recovery_combatseq.png",
        "YlGn", 0, 1,
    )
    make_heatmap(
        "combatseq", "agreement",
        "Agreement vs DESeq2 — ComBat-seq counts\n"
        "(Independent threshold = adaptive L-method knee per experiment)",
        OUT_DIR / "heatmap_agreement_combatseq.png",
        "RdYlGn", 0.85, 1,
    )
    make_heatmap(
        "raw", "recovery",
        "Recovery vs DESeq2 — Raw counts\n"
        "(Independent threshold = adaptive L-method knee per experiment)",
        OUT_DIR / "heatmap_recovery_raw.png",
        "YlGn", 0, 1,
    )
    make_heatmap(
        "raw", "agreement",
        "Agreement vs DESeq2 — Raw counts\n"
        "(Independent threshold = adaptive L-method knee per experiment)",
        OUT_DIR / "heatmap_agreement_raw.png",
        "RdYlGn", 0.85, 1,
    )
