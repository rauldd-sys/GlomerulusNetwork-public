#!/usr/bin/env python3
"""Combined barplot: genes input + treated DEGs across all experiments,
filter modes, and bin thresholds in one figure."""

from pathlib import Path
import sys
import warnings
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from NORDic.UTILS.utils_state import binarize_experiments  # noqa: E402
from glomerulus.collapse import collapse_signature  # noqa: E402
from glomerulus.orchestration import _load_exp_matrix, _filter_low_expression  # noqa: E402

DATA_DIR = PROJECT_ROOT / "data" / "podocyte_data"
COMBAT_DIR = DATA_DIR / "combatseq_counts"
META = {"annotation", "perturbed", "perturbation", "cell_line", "sigid"}

KNEE = json.loads((DATA_DIR / "heatmap_filter_test" / "independent_filter_thresholds.json").read_text())

EXPERIMENTS = {
    "VASN_KD": {"file": "NGS21-103_PARCC.csv", "n_control": 3},
    "LATS2_OE": {"file": "GSE114987_LATS2.csv", "n_control": 4},
    "RARRES1_OE": {"file": "GSE151484_RARRES1_OE.csv", "n_control": 3},
    "GPR124_OE": {"file": "GSE280773_GPR124.csv", "n_control": 3},
}

BIN_THRESHOLDS = [0.01, 0.05, 0.10, 0.20, 0.30, 0.50]

FILTERS = [
    ("no_filter", None, "#d62728"),
    ("allzero", 0.0, "#ff7f0e"),
    ("knee", "knee", "#2ca02c"),
]


def compute_data():
    rows = []
    for name, cfg in EXPERIMENTS.items():
        df, ctrl, treat = _load_exp_matrix(name, cfg, COMBAT_DIR)
        knee_val = KNEE[name]

        for filt_label, mmc, _ in FILTERS:
            if mmc is None:
                filt = df
            elif mmc == "knee":
                filt = _filter_low_expression(df, min_mean_count=knee_val)
            else:
                filt = _filter_low_expression(df, min_mean_count=mmc)

            n_genes = filt.shape[0]

            for bt in BIN_THRESHOLDS:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    binary = binarize_experiments(filt.astype(float), thres=bt, njobs=1)
                treat_sig = collapse_signature(binary, treat)
                treat_det = int(treat_sig.notna().sum())
                treat_up = int((treat_sig == 1).sum())
                treat_down = int((treat_sig == 0).sum())

                rows.append({
                    "experiment": name, "filter": filt_label,
                    "knee_val": knee_val, "bin_threshold": bt,
                    "n_genes": n_genes, "treat_det": treat_det,
                    "treat_up": treat_up, "treat_down": treat_down,
                })

        print(f"  {name} done")

    return pd.DataFrame(rows)


def plot(results: pd.DataFrame, out_path: Path):
    exp_names = list(EXPERIMENTS.keys())
    n_exp = len(exp_names)
    n_bt = len(BIN_THRESHOLDS)
    n_filt = len(FILTERS)

    fig, axes = plt.subplots(2, 1, figsize=(max(22, n_exp * n_bt * 0.8), 12),
                             gridspec_kw={"height_ratios": [1, 2.5]})

    # ── Top: genes input to binarization (one bar group per experiment) ──
    ax_top = axes[0]
    x_exp = np.arange(n_exp)
    bar_w = 0.25
    for i, (filt_label, _, color) in enumerate(FILTERS):
        vals = []
        for exp in exp_names:
            row = results[(results["experiment"] == exp) &
                          (results["filter"] == filt_label)]
            vals.append(row["n_genes"].iloc[0])
        bars = ax_top.bar(x_exp + i * bar_w, vals, bar_w, color=color,
                          label=filt_label, edgecolor="white", alpha=0.85)
        for bar, val in zip(bars, vals):
            ax_top.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 300,
                        f"{val:,}", ha="center", va="bottom", fontsize=7,
                        fontweight="bold", rotation=0)

    ax_top.set_xticks(x_exp + bar_w)
    ax_top.set_xticklabels(exp_names, fontsize=11, fontweight="bold")
    ax_top.set_ylabel("Genes input to binarization", fontsize=11)
    ax_top.set_title("Genes input per experiment × filter mode (ComBat-seq counts)",
                     fontsize=13, fontweight="bold")
    ax_top.legend(fontsize=9)
    ax_top.grid(True, axis="y", alpha=0.3)

    # ── Bottom: treated DEGs across all bin thresholds ──
    ax_bot = axes[1]

    # Group: for each experiment, show n_bt groups of n_filt bars
    total_groups = n_exp * n_bt
    group_width = n_filt * 0.7 + 0.3  # bars + gap
    x_positions = []
    x_labels = []
    x_exp_centers = []

    pos = 0
    for ei, exp in enumerate(exp_names):
        exp_start = pos
        for bi, bt in enumerate(BIN_THRESHOLDS):
            group_center = pos + (n_filt - 1) * 0.35
            x_positions.append(pos)
            x_labels.append(f"{bt:.3g}")
            pos += group_width
        exp_end = pos - group_width + (n_filt - 1) * 0.35
        x_exp_centers.append((exp_start + exp_end) / 2)
        pos += group_width * 0.5  # extra gap between experiments

    # Draw bars
    for ei, exp in enumerate(exp_names):
        for bi, bt in enumerate(BIN_THRESHOLDS):
            group_idx = ei * n_bt + bi
            base_x = x_positions[group_idx]
            for fi, (filt_label, _, color) in enumerate(FILTERS):
                row = results[(results["experiment"] == exp) &
                              (results["filter"] == filt_label) &
                              (results["bin_threshold"] == bt)]
                if row.empty:
                    continue
                r = row.iloc[0]
                x = base_x + fi * 0.7
                # Stacked: down (lighter) + up (darker)
                ax_bot.bar(x, r["treat_down"], 0.6, color=color, alpha=0.5,
                           edgecolor="white")
                ax_bot.bar(x, r["treat_up"], 0.6, bottom=r["treat_down"],
                           color=color, alpha=1.0, edgecolor="white")
                # Label total
                total = r["treat_det"]
                ax_bot.text(x, total + 200, f"{total:,}",
                            ha="center", va="bottom", fontsize=5,
                            rotation=90, fontweight="bold")

    # X-axis: threshold labels
    tick_x = [x_positions[i] + (n_filt - 1) * 0.35 for i in range(len(x_positions))]
    ax_bot.set_xticks(tick_x)
    ax_bot.set_xticklabels(x_labels * 1, fontsize=7, rotation=45)

    # Experiment labels below
    for center, exp in zip(x_exp_centers, exp_names):
        ax_bot.text(center, -0.08, exp, transform=ax_bot.get_xaxis_transform(),
                    ha="center", va="top", fontsize=11, fontweight="bold",
                    color="#333333")

    # Separator lines between experiments
    for ei in range(1, n_exp):
        sep_x = (x_positions[ei * n_bt] + x_positions[ei * n_bt - 1] +
                 (n_filt - 1) * 0.7) / 2
        ax_bot.axvline(sep_x, color="gray", linestyle="--", alpha=0.4, linewidth=1)

    ax_bot.set_ylabel("Treated DEGs (up + down)", fontsize=11)
    ax_bot.set_title("Treated DEGs per bin threshold × filter mode\n"
                     "(lighter = down, darker = up)",
                     fontsize=13, fontweight="bold")
    ax_bot.grid(True, axis="y", alpha=0.3)

    # Legend
    from matplotlib.patches import Patch
    legend_elements = [Patch(facecolor=c, label=f) for f, _, c in FILTERS]
    ax_bot.legend(handles=legend_elements, fontsize=9, loc="upper left")

    fig.tight_layout()
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"Saved: {out_path}")
    plt.close(fig)


if __name__ == "__main__":
    results = compute_data()
    out_dir = DATA_DIR / "heatmap_filter_test"
    results.to_csv(out_dir / "combined_barplot_data.csv", index=False)
    plot(results, out_dir / "combined_barplot_all.png")
