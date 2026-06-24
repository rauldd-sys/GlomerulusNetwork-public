#!/usr/bin/env python3
"""Plot binarization filter comparison: 4 modes × 16 thresholds × 4 experiments.

Generates:
  1. Summary plot: mean treated DEGs per experiment across thresholds
  2. Per-experiment panels at key thresholds
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = PROJECT_ROOT / "data" / "podocyte_data"

MODES = ["perexp_nofilter", "perexp_filtered", "pooled_nofilter", "pooled_filtered"]
MODE_LABELS = {
    "perexp_nofilter": "Per-exp (no filter)",
    "perexp_filtered": "Per-exp (filtered)",
    "pooled_nofilter": "Pooled (no filter, fillna 0)",
    "pooled_filtered": "Pooled (filtered, NaN mask)",
}
MODE_COLORS = {
    "perexp_nofilter": "#d62728",
    "perexp_filtered": "#2ca02c",
    "pooled_nofilter": "#ff7f0e",
    "pooled_filtered": "#1f77b4",
}
MODE_STYLES = {
    "perexp_nofilter": "--",
    "perexp_filtered": "-",
    "pooled_nofilter": "--",
    "pooled_filtered": "-",
}


def plot_summary(df: pd.DataFrame, out_path: Path):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6))

    summary = df.groupby(["mode", "threshold"]).agg(
        mean_treat=("treat_det", "mean"),
        mean_ctrl=("ctrl_det", "mean"),
    ).reset_index()

    for mode in MODES:
        sub = summary[summary["mode"] == mode].sort_values("threshold")
        ax1.plot(sub["threshold"], sub["mean_treat"],
                 label=MODE_LABELS[mode], color=MODE_COLORS[mode],
                 linestyle=MODE_STYLES[mode], linewidth=2, marker="o", markersize=4)
        ax2.plot(sub["threshold"], sub["mean_ctrl"],
                 label=MODE_LABELS[mode], color=MODE_COLORS[mode],
                 linestyle=MODE_STYLES[mode], linewidth=2, marker="o", markersize=4)

    for ax, title in [(ax1, "Treated DEGs"), (ax2, "Control DEGs")]:
        ax.set_xlabel("Binarization threshold (ζ)", fontsize=12)
        ax.set_ylabel("Mean determinate genes per experiment", fontsize=12)
        ax.set_title(title, fontsize=13, fontweight="bold")
        ax.legend(fontsize=9, loc="upper left")
        ax.grid(True, alpha=0.3)
        ax.set_xlim(0, 0.52)

    fig.suptitle("Zero-gene filter effect on ComBat-seq binarization\n"
                 "(NORDic qnorm → min-max → threshold → majority-vote collapse)",
                 fontsize=14, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"Saved: {out_path}")
    plt.close(fig)


def plot_per_experiment(df: pd.DataFrame, out_path: Path):
    experiments = df["experiment"].unique()
    fig, axes = plt.subplots(2, 2, figsize=(16, 12))

    for ax, exp in zip(axes.flat, experiments):
        sub_exp = df[df["experiment"] == exp]
        for mode in MODES:
            sub = sub_exp[sub_exp["mode"] == mode].sort_values("threshold")
            ax.plot(sub["threshold"], sub["treat_det"],
                    label=MODE_LABELS[mode], color=MODE_COLORS[mode],
                    linestyle=MODE_STYLES[mode], linewidth=2, marker="o", markersize=3)

        ax.set_title(exp, fontsize=13, fontweight="bold")
        ax.set_xlabel("Threshold (ζ)", fontsize=11)
        ax.set_ylabel("Treated DEGs", fontsize=11)
        ax.legend(fontsize=8)
        ax.grid(True, alpha=0.3)
        ax.set_xlim(0, 0.52)

        # Add inset for low thresholds
        inset = ax.inset_axes([0.45, 0.45, 0.50, 0.50])
        for mode in MODES:
            sub = sub_exp[sub_exp["mode"] == mode].sort_values("threshold")
            low = sub[sub["threshold"] <= 0.10]
            inset.plot(low["threshold"], low["treat_det"],
                       color=MODE_COLORS[mode], linestyle=MODE_STYLES[mode],
                       linewidth=1.5, marker="o", markersize=3)
        inset.set_xlim(0, 0.11)
        inset.set_title("ζ ≤ 0.10", fontsize=9)
        inset.grid(True, alpha=0.3)
        inset.tick_params(labelsize=8)

    fig.suptitle("Per-experiment treated DEGs: filter comparison\n"
                 "Dashed = no filter (artifact), Solid = filtered (correct)",
                 fontsize=14, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"Saved: {out_path}")
    plt.close(fig)


def plot_bar_comparison(df: pd.DataFrame, out_path: Path):
    """Bar chart at threshold=0.10 comparing all 4 modes per experiment."""
    sub = df[df["threshold"] == 0.10].copy()
    experiments = list(sub["experiment"].unique())

    fig, ax = plt.subplots(figsize=(14, 7))
    x = range(len(experiments))
    width = 0.2

    for i, mode in enumerate(MODES):
        mode_data = sub[sub["mode"] == mode].set_index("experiment")
        vals = [mode_data.loc[e, "treat_det"] for e in experiments]
        bars = ax.bar([xi + i * width for xi in x], vals, width,
                      label=MODE_LABELS[mode], color=MODE_COLORS[mode],
                      alpha=0.85, edgecolor="white")
        for bar, val in zip(bars, vals):
            ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 200,
                    f"{val:,}", ha="center", va="bottom", fontsize=8)

    ax.set_xticks([xi + 1.5 * width for xi in x])
    ax.set_xticklabels(experiments, fontsize=11)
    ax.set_ylabel("Treated DEGs after collapse", fontsize=12)
    ax.set_title("Binarization at ζ=0.10: effect of zero-gene filter\n"
                 "49k ComBat-seq counts, NORDic binarize_experiments + majority-vote collapse",
                 fontsize=13, fontweight="bold")
    ax.legend(fontsize=10)
    ax.grid(True, axis="y", alpha=0.3)

    fig.tight_layout()
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"Saved: {out_path}")
    plt.close(fig)


if __name__ == "__main__":
    csv_path = DATA_DIR / "binarization_filter_comparison.csv"
    df = pd.read_csv(csv_path)

    plot_summary(df, DATA_DIR / "filter_comparison_summary.png")
    plot_per_experiment(df, DATA_DIR / "filter_comparison_per_experiment.png")
    plot_bar_comparison(df, DATA_DIR / "filter_comparison_bar_t010.png")
