#!/usr/bin/env python3
"""Plot binarization comparison: raw vs combatseq, per-exp vs pooled.

Produces three figures:
  1. Average determinate DEGs per experiment (not summed) + zoom panel
  2. Per-experiment breakdown (4 subplots), full range + zoom inset
  3. Up vs down stacked bars for combatseq modes

Usage:
    python plot_binarization_comparison.py
"""

from __future__ import annotations
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = PROJECT_ROOT / "data" / "podocyte_data"
CSV_PATH = DATA_DIR / "binarization_comparison.csv"
OUT_DIR = DATA_DIR

MODE_LABELS = {
    "raw_perexp": "Raw \u2014 per-experiment",
    "raw_pooled": "Raw \u2014 pooled",
    "combatseq_perexp": "ComBat-seq \u2014 per-experiment",
    "combatseq_pooled": "ComBat-seq \u2014 pooled",
}
MODE_COLORS = {
    "raw_perexp": "#1565C0",
    "raw_pooled": "#64B5F6",
    "combatseq_perexp": "#C62828",
    "combatseq_pooled": "#EF9A9A",
}
MODE_STYLES = {
    "raw_perexp": "-",
    "raw_pooled": "--",
    "combatseq_perexp": "-",
    "combatseq_pooled": "--",
}
MODE_MARKERS = {
    "raw_perexp": "o",
    "raw_pooled": "s",
    "combatseq_perexp": "o",
    "combatseq_pooled": "s",
}
MODE_ORDER = ["raw_perexp", "raw_pooled", "combatseq_perexp", "combatseq_pooled"]

# Gene universe sizes for reference lines
RAW_GENES = 87_929
COMBAT_GENES = 49_542

EXP_NAMES = ["VASN_KD", "LATS2_OE", "RARRES1_OE", "GPR124_OE"]
EXP_TITLES = {
    "VASN_KD": "VASN KD (Pod1, n=3+3)",
    "LATS2_OE": "LATS2 OE (Pod2, n=4+4)",
    "RARRES1_OE": "RARRES1 OE (Pod3, n=3+3)",
    "GPR124_OE": "GPR124 OE (Pod4, n=3+3)",
}


def load_data():
    return pd.read_csv(CSV_PATH)


def fig1_summary(df: pd.DataFrame):
    """Average determinate DEGs per experiment (actual gene counts, not summed)."""
    avg = (
        df.groupby(["mode", "threshold"])
        .agg(mean_det=("det", "mean"), mean_up=("up", "mean"),
             mean_down=("down", "mean"), mean_undet=("undet", "mean"))
        .reset_index()
    )

    fig, axes = plt.subplots(1, 2, figsize=(15, 5.5))

    # Left: full range
    ax = axes[0]
    for mode in MODE_ORDER:
        sub = avg[avg["mode"] == mode].sort_values("threshold")
        ax.plot(sub["threshold"], sub["mean_det"],
                label=MODE_LABELS[mode], color=MODE_COLORS[mode],
                linestyle=MODE_STYLES[mode], marker=MODE_MARKERS[mode],
                markersize=5, linewidth=2)
    ax.axhline(RAW_GENES, color="#1565C0", alpha=0.25, linestyle=":", linewidth=1)
    ax.text(0.42, RAW_GENES + 1500, f"raw gene universe ({RAW_GENES:,})",
            fontsize=7, color="#1565C0", alpha=0.5)
    ax.axhline(COMBAT_GENES, color="#C62828", alpha=0.25, linestyle=":", linewidth=1)
    ax.text(0.42, COMBAT_GENES + 1500, f"combatseq gene universe ({COMBAT_GENES:,})",
            fontsize=7, color="#C62828", alpha=0.5)
    ax.set_xlabel("Binarization threshold (\u03b6)", fontsize=11)
    ax.set_ylabel("Determinate genes per experiment (mean)", fontsize=11)
    ax.set_title("Full threshold range", fontsize=12)
    ax.legend(fontsize=8, loc="upper left")
    ax.grid(True, alpha=0.3)
    ax.set_xlim(-0.01, 0.52)
    ax.set_ylim(0, RAW_GENES * 1.08)
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda x, _: f"{x/1000:.0f}k"))

    # Right: zoom 0.01-0.10
    ax = axes[1]
    for mode in MODE_ORDER:
        sub = avg[(avg["mode"] == mode) & (avg["threshold"] <= 0.10)].sort_values("threshold")
        ax.plot(sub["threshold"], sub["mean_det"],
                label=MODE_LABELS[mode], color=MODE_COLORS[mode],
                linestyle=MODE_STYLES[mode], marker=MODE_MARKERS[mode],
                markersize=6, linewidth=2)
    ax.set_xlabel("Binarization threshold (\u03b6)", fontsize=11)
    ax.set_ylabel("Determinate genes per experiment (mean)", fontsize=11)
    ax.set_title("Zoom: low thresholds (0.01\u20130.10)", fontsize=12)
    ax.legend(fontsize=8, loc="upper left")
    ax.grid(True, alpha=0.3)
    ax.set_xlim(0.005, 0.105)
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda x, _: f"{x/1000:.0f}k"))

    fig.suptitle(
        "Binarization mode comparison: mean determinate genes per experiment",
        fontsize=13, fontweight="bold", y=1.01,
    )
    fig.tight_layout()
    path = OUT_DIR / "binarization_comparison_total.png"
    fig.savefig(path, dpi=140, bbox_inches="tight")
    print(f"Saved: {path}")
    plt.close(fig)


def fig2_per_experiment(df: pd.DataFrame):
    """Per-experiment panels with zoom inset for low thresholds."""
    fig, axes = plt.subplots(2, 2, figsize=(15, 11))

    for idx, exp_name in enumerate(EXP_NAMES):
        ax = axes[idx // 2, idx % 2]
        exp_data = df[df["experiment"] == exp_name]

        # Determine gene universe for this experiment
        max_raw = exp_data[exp_data["mode"] == "raw_perexp"]["det"].max()
        max_cs = exp_data[exp_data["mode"] == "combatseq_perexp"]["det"].max()

        for mode in MODE_ORDER:
            sub = exp_data[exp_data["mode"] == mode].sort_values("threshold")
            ax.plot(sub["threshold"], sub["det"],
                    label=MODE_LABELS[mode], color=MODE_COLORS[mode],
                    linestyle=MODE_STYLES[mode], marker=MODE_MARKERS[mode],
                    markersize=4, linewidth=1.8)

        # Reference lines
        ax.axhline(RAW_GENES, color="#1565C0", alpha=0.2, linestyle=":", linewidth=1)
        ax.axhline(COMBAT_GENES, color="#C62828", alpha=0.2, linestyle=":", linewidth=1)

        ax.set_title(EXP_TITLES[exp_name], fontsize=12, fontweight="bold")
        ax.set_xlabel("Threshold (\u03b6)", fontsize=10)
        ax.set_ylabel("Determinate genes", fontsize=10)
        ax.grid(True, alpha=0.3)
        ax.set_xlim(-0.01, 0.52)
        ax.set_ylim(0, RAW_GENES * 1.08)
        ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda x, _: f"{x/1000:.0f}k"))

        if idx == 0:
            ax.legend(fontsize=7, loc="upper left")

        # Inset: zoom 0.01-0.10
        inset = ax.inset_axes([0.45, 0.08, 0.52, 0.42])
        for mode in MODE_ORDER:
            sub = exp_data[(exp_data["mode"] == mode) & (exp_data["threshold"] <= 0.10)]
            sub = sub.sort_values("threshold")
            inset.plot(sub["threshold"], sub["det"],
                       color=MODE_COLORS[mode], linestyle=MODE_STYLES[mode],
                       marker=MODE_MARKERS[mode], markersize=3, linewidth=1.3)
        inset.set_xlim(0.005, 0.105)
        inset.set_title("zoom 0.01\u20130.10", fontsize=7, pad=2)
        inset.tick_params(labelsize=7)
        inset.yaxis.set_major_formatter(plt.FuncFormatter(lambda x, _: f"{x/1000:.0f}k"))
        inset.grid(True, alpha=0.2)

    fig.suptitle(
        "Per-experiment binarization: determinate genes vs threshold",
        fontsize=14, fontweight="bold",
    )
    fig.tight_layout()
    path = OUT_DIR / "binarization_comparison_per_experiment.png"
    fig.savefig(path, dpi=140, bbox_inches="tight")
    print(f"Saved: {path}")
    plt.close(fig)


def fig3_up_vs_down(df: pd.DataFrame):
    """Per-experiment up vs down at key thresholds for all 4 modes."""
    key_thresholds = [0.01, 0.03, 0.05, 0.07, 0.10, 0.25]

    fig, axes = plt.subplots(2, 2, figsize=(15, 10))

    for idx, exp_name in enumerate(EXP_NAMES):
        ax = axes[idx // 2, idx % 2]
        exp_data = df[(df["experiment"] == exp_name) &
                      (df["threshold"].isin(key_thresholds))]

        n_thresh = len(key_thresholds)
        n_modes = len(MODE_ORDER)
        bar_w = 0.18
        x = np.arange(n_thresh)

        for m_idx, mode in enumerate(MODE_ORDER):
            sub = exp_data[exp_data["mode"] == mode].set_index("threshold").reindex(key_thresholds)
            offset = (m_idx - (n_modes - 1) / 2) * bar_w
            ax.bar(x + offset, sub["up"], bar_w * 0.95,
                   color=MODE_COLORS[mode], alpha=0.85, label=f"{MODE_LABELS[mode]} (up)")
            ax.bar(x + offset, sub["down"], bar_w * 0.95, bottom=sub["up"],
                   color=MODE_COLORS[mode], alpha=0.45, label=f"{MODE_LABELS[mode]} (down)")

        ax.set_xticks(x)
        ax.set_xticklabels([f"{t:.2f}" for t in key_thresholds])
        ax.set_xlabel("Threshold (\u03b6)", fontsize=10)
        ax.set_ylabel("Genes", fontsize=10)
        ax.set_title(EXP_TITLES[exp_name], fontsize=11, fontweight="bold")
        ax.grid(True, alpha=0.2, axis="y")
        ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda x, _: f"{x/1000:.0f}k"))

        if idx == 0:
            # Custom legend: mode colors only (dark=up, light=down)
            from matplotlib.patches import Patch
            handles = []
            for mode in MODE_ORDER:
                handles.append(Patch(facecolor=MODE_COLORS[mode], alpha=0.85,
                                     label=MODE_LABELS[mode]))
            handles.append(Patch(facecolor="gray", alpha=0.85, label="Up (solid)"))
            handles.append(Patch(facecolor="gray", alpha=0.40, label="Down (faded)"))
            ax.legend(handles=handles, fontsize=6, loc="upper left", ncol=2)

    fig.suptitle(
        "Up vs down regulated genes by experiment and binarization mode",
        fontsize=13, fontweight="bold",
    )
    fig.tight_layout()
    path = OUT_DIR / "binarization_comparison_up_down.png"
    fig.savefig(path, dpi=140, bbox_inches="tight")
    print(f"Saved: {path}")
    plt.close(fig)


if __name__ == "__main__":
    df = load_data()
    fig1_summary(df)
    fig2_per_experiment(df)
    fig3_up_vs_down(df)
    print("Done.")
