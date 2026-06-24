#!/usr/bin/env python3
"""Compare NORDic binarization (with independent filter) against DESeq2 ground truth.

For each experiment at its knee-detected filter threshold, sweep binarization
thresholds and compute recovery + agreement metrics vs DESeq2 binarized DEGs.

Usage:
    python deseq2_recovery_comparison.py
"""

from __future__ import annotations

import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from NORDic.UTILS.utils_state import binarize_experiments  # noqa: E402
from glomerulus.collapse import collapse_signature  # noqa: E402
from glomerulus.metrics import metrics, recovery  # noqa: E402
from glomerulus.orchestration import _load_exp_matrix, _filter_low_expression  # noqa: E402

DATA_DIR = PROJECT_ROOT / "data" / "podocyte_data"
COMBAT_DIR = DATA_DIR / "combatseq_counts"

EXPERIMENTS = {
    "VASN_KD": {
        "file": "NGS21-103_PARCC.csv",
        "n_control": 3,
        "deseq_file": PROJECT_ROOT / "data" / "PARCC" / "PARCC_DESeq2_podocyte_results_binarized.csv",
    },
    "LATS2_OE": {
        "file": "GSE114987_LATS2.csv",
        "n_control": 4,
        "deseq_file": PROJECT_ROOT / "data" / "geo_downloads" / "GSE114987" / "GSE114987_DESeq2_podocyte_results_binarized.csv",
    },
    "RARRES1_OE": {
        "file": "GSE151484_RARRES1_OE.csv",
        "n_control": 3,
        "deseq_file": PROJECT_ROOT / "data" / "geo_downloads" / "GSE151484" / "GSE151484_RARRES1_OE_DESeq2_podocyte_results_binarized.csv",
    },
    "GPR124_OE": {
        "file": "GSE280773_GPR124.csv",
        "n_control": 3,
        "deseq_file": PROJECT_ROOT / "data" / "geo_downloads" / "GSE280773" / "GSE280773_GPR124_OE_DESeq2_podocyte_results_binarized.csv",
    },
}

META_ROWS = {"annotation", "perturbed", "perturbation", "cell_line", "sigid"}

BIN_THRESHOLDS = [0.01, 0.025, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50]

# Knee thresholds from compute_independent_filter.py
KNEE_THRESHOLDS = json.loads(
    (DATA_DIR / "independent_filter_thresholds.json").read_text()
)


def load_deseq_signature(path: Path) -> pd.Series:
    df = pd.read_csv(path, index_col=0)
    col = df.columns[0]
    df = df.loc[~df.index.isin(META_ROWS)]
    return pd.to_numeric(df[col], errors="coerce")


def run():
    rows = []

    for name, cfg in EXPERIMENTS.items():
        knee = KNEE_THRESHOLDS[name]
        deseq_sig = load_deseq_signature(cfg["deseq_file"])
        n_deseq_det = int(deseq_sig.notna().sum())

        df, ctrl_cols, treat_cols = _load_exp_matrix(
            name, {"file": cfg["file"], "n_control": cfg["n_control"]}, COMBAT_DIR
        )

        for bt in BIN_THRESHOLDS:
            # With independent filter at knee threshold
            filtered = _filter_low_expression(df, min_mean_count=knee)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                binary = binarize_experiments(filtered.astype(float), thres=bt, njobs=1)
            treat_sig = collapse_signature(binary, treat_cols)
            ctrl_sig = collapse_signature(binary, ctrl_cols)

            # Recovery: how many DESeq2 DEGs does NORDic recover?
            rec_treat = recovery(treat_sig, deseq_sig)
            rec_ctrl = recovery(ctrl_sig, deseq_sig)

            # Agreement: on shared determinate genes, do they agree?
            met_treat = metrics(treat_sig, deseq_sig)
            met_ctrl = metrics(ctrl_sig, deseq_sig)

            n_treat_det = int(treat_sig.notna().sum())
            n_ctrl_det = int(ctrl_sig.notna().sum())

            rows.append({
                "experiment": name,
                "bin_threshold": bt,
                "knee_threshold": knee,
                "n_deseq_det": n_deseq_det,
                "n_nordic_treat_det": n_treat_det,
                "n_nordic_ctrl_det": n_ctrl_det,
                "treat_recovery": rec_treat["recovery"],
                "treat_n_match": rec_treat["n_match"],
                "treat_n_disagree": rec_treat["n_disagree"],
                "treat_n_miss": rec_treat["n_test_nan"],
                "treat_agreement": met_treat["agreement"],
                "treat_jaccard": met_treat["jaccard"],
                "treat_n_shared": met_treat["n_shared"],
                "ctrl_recovery": rec_ctrl["recovery"],
                "ctrl_agreement": met_ctrl["agreement"],
            })

        print(f"{name}: done ({n_deseq_det} DESeq2 DEGs, knee={knee})")

    results = pd.DataFrame(rows)

    # Print table
    print("\n" + "=" * 110)
    print("RECOVERY & AGREEMENT: NORDic treated sig vs DESeq2 (at knee filter thresholds)")
    print("=" * 110)
    print(f"{'Experiment':<14} {'ζ':>5} {'DESeq2':>7} {'NORDic':>7} "
          f"{'Recovery':>9} {'Match':>6} {'Disagr':>7} {'Miss':>5} "
          f"{'Agreement':>10} {'Jaccard':>8}")
    print("-" * 110)
    for _, r in results.iterrows():
        print(f"{r['experiment']:<14} {r['bin_threshold']:>5.3f} "
              f"{r['n_deseq_det']:>7} {r['n_nordic_treat_det']:>7} "
              f"{r['treat_recovery']:>9.3f} {r['treat_n_match']:>6} "
              f"{r['treat_n_disagree']:>7} {r['treat_n_miss']:>5} "
              f"{r['treat_agreement']:>10.3f} {r['treat_jaccard']:>8.3f}")

    out_csv = DATA_DIR / "deseq2_recovery_comparison.csv"
    results.to_csv(out_csv, index=False)
    print(f"\nSaved: {out_csv}")

    # Plot
    plot_results(results, DATA_DIR / "deseq2_recovery_comparison.png")


def plot_results(results: pd.DataFrame, out_path: Path):
    experiments = results["experiment"].unique()
    fig, axes = plt.subplots(2, 2, figsize=(16, 12))

    for ax, exp in zip(axes.flat, experiments):
        sub = results[results["experiment"] == exp].sort_values("bin_threshold")
        knee = sub["knee_threshold"].iloc[0]
        n_deseq = sub["n_deseq_det"].iloc[0]

        ax2 = ax.twinx()

        # Recovery (left y-axis)
        l1, = ax.plot(sub["bin_threshold"], sub["treat_recovery"],
                      "g-o", linewidth=2, markersize=5, label="Recovery")
        # Agreement (left y-axis)
        l2, = ax.plot(sub["bin_threshold"], sub["treat_agreement"],
                      "b-s", linewidth=2, markersize=5, label="Agreement")
        # Jaccard (left y-axis)
        l3, = ax.plot(sub["bin_threshold"], sub["treat_jaccard"],
                      "m-^", linewidth=2, markersize=5, label="Jaccard")

        # NORDic DEGs (right y-axis, log scale)
        l4, = ax2.plot(sub["bin_threshold"], sub["n_nordic_treat_det"],
                       "r--d", linewidth=1.5, markersize=4, alpha=0.7,
                       label="NORDic DEGs")
        ax2.axhline(n_deseq, color="gray", linestyle=":", alpha=0.5)
        ax2.set_ylabel("NORDic treated DEGs", fontsize=10, color="red")
        ax2.tick_params(axis="y", labelcolor="red")

        ax.set_xlabel("Binarization threshold (ζ)", fontsize=11)
        ax.set_ylabel("Score (0-1)", fontsize=11)
        ax.set_title(f"{exp}  (knee={knee}, DESeq2={n_deseq} DEGs)",
                     fontsize=12, fontweight="bold")
        ax.set_ylim(-0.05, 1.05)
        ax.grid(True, alpha=0.3)

        lines = [l1, l2, l3, l4]
        labels = [l.get_label() for l in lines]
        ax.legend(lines, labels, fontsize=8, loc="center right")

    fig.suptitle("NORDic binarization vs DESeq2: recovery & agreement\n"
                 "Per-experiment, independent-filtered at adaptive knee threshold",
                 fontsize=14, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"Plot saved: {out_path}")
    plt.close(fig)


if __name__ == "__main__":
    run()
