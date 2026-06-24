#!/usr/bin/env python3
"""Compare binarization: per-exp vs pooled, with and without zero-gene filter.

Tests 8 modes (combatseq only, both filter states):
  1. combatseq_perexp_nofilter
  2. combatseq_perexp_filtered
  3. combatseq_pooled_nofilter      (outer join + fillna(0) — the broken way)
  4. combatseq_pooled_filtered      (outer join + NaN — the fixed way)

Uses NORDic's actual binarize_experiments for correctness.

Usage:
    python binarization_filter_comparison.py
"""

from __future__ import annotations

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from NORDic.UTILS.utils_state import binarize_experiments  # noqa: E402
from glomerulus.collapse import collapse_signature  # noqa: E402

DATA_DIR = PROJECT_ROOT / "data" / "podocyte_data"
COMBAT_DIR = DATA_DIR / "combatseq_counts"

EXPERIMENTS = {
    "VASN_KD": {
        "file": "NGS21-103_PARCC.csv",
        "n_control": 3,
    },
    "LATS2_OE": {
        "file": "GSE114987_LATS2.csv",
        "n_control": 3,
    },
    "RARRES1_OE": {
        "file": "GSE151484_RARRES1_OE.csv",
        "n_control": 4,
    },
    "GPR124_OE": {
        "file": "GSE280773_GPR124.csv",
        "n_control": 3,
    },
}

THRESHOLDS = [0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10,
              0.15, 0.20, 0.25, 0.30, 0.40, 0.50]

META_ROWS = {"annotation", "perturbed", "perturbation", "cell_line", "sigid"}


def load_experiment(counts_dir: Path, cfg: dict) -> tuple[pd.DataFrame, list, list]:
    path = counts_dir / cfg["file"]
    df = pd.read_csv(path, index_col=0)
    df = df.loc[~df.index.isin(META_ROWS)]
    df = df.apply(pd.to_numeric, errors="coerce")
    n_ctrl = cfg["n_control"]
    return df, list(df.columns[:n_ctrl]), list(df.columns[n_ctrl:])


def filter_zero_genes(df: pd.DataFrame) -> pd.DataFrame:
    """Drop genes with zero counts across ALL samples."""
    return df.loc[df.sum(axis=1) > 0]


def nordic_binarize(df: pd.DataFrame, thres: float) -> pd.DataFrame:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return binarize_experiments(df.astype(float), thres=thres, njobs=1)


def count_degs(binary: pd.DataFrame, ctrl_cols: list, treat_cols: list) -> dict:
    ctrl_sig = collapse_signature(binary, ctrl_cols)
    treat_sig = collapse_signature(binary, treat_cols)
    ctrl_det = int(ctrl_sig.notna().sum())
    treat_det = int(treat_sig.notna().sum())
    treat_up = int((treat_sig == 1).sum())
    treat_down = int((treat_sig == 0).sum())
    union_det = int((ctrl_sig.notna() | treat_sig.notna()).sum())
    return {
        "ctrl_det": ctrl_det,
        "treat_det": treat_det,
        "treat_up": treat_up,
        "treat_down": treat_down,
        "union_det": union_det,
        "n_genes": len(binary),
    }


def run():
    # Load all experiments
    raw_frames = {}
    for name, cfg in EXPERIMENTS.items():
        raw_frames[name] = load_experiment(COMBAT_DIR, cfg)

    rows = []

    for thres in THRESHOLDS:
        # ── Per-experiment: no filter vs filtered ──
        for name, cfg in EXPERIMENTS.items():
            df, ctrl, treat = raw_frames[name]

            # No filter
            binary = nordic_binarize(df, thres)
            stats = count_degs(binary, ctrl, treat)
            rows.append({"mode": "perexp_nofilter", "threshold": thres,
                         "experiment": name, **stats})

            # Filtered
            filt = filter_zero_genes(df)
            binary_f = nordic_binarize(filt, thres)
            stats_f = count_degs(binary_f, ctrl, treat)
            rows.append({"mode": "perexp_filtered", "threshold": thres,
                         "experiment": name, **stats_f})

        # ── Pooled: no filter (fillna 0) vs filtered (NaN) ──
        # Build pooled matrices
        frames_nofilter = []
        frames_filtered = []
        col_map = {}
        for name, cfg in EXPERIMENTS.items():
            df, ctrl, treat = raw_frames[name]
            new_ctrl = [f"{name}__{c}" for c in ctrl]
            new_treat = [f"{name}__{c}" for c in treat]
            col_map[name] = {"ctrl": new_ctrl, "treat": new_treat}

            df_nf = df.copy()
            df_nf.columns = new_ctrl + new_treat
            frames_nofilter.append(df_nf)

            df_f = filter_zero_genes(df).copy()
            df_f.columns = new_ctrl + new_treat
            frames_filtered.append(df_f)

        pooled_nf = pd.concat(frames_nofilter, axis=1, join="outer").fillna(0)
        pooled_f = pd.concat(frames_filtered, axis=1, join="outer")  # NaN stays

        binary_nf = nordic_binarize(pooled_nf, thres)
        binary_f = nordic_binarize(pooled_f, thres)

        for name in EXPERIMENTS:
            cm = col_map[name]
            stats_nf = count_degs(binary_nf, cm["ctrl"], cm["treat"])
            rows.append({"mode": "pooled_nofilter", "threshold": thres,
                         "experiment": name, **stats_nf})

            stats_f = count_degs(binary_f, cm["ctrl"], cm["treat"])
            rows.append({"mode": "pooled_filtered", "threshold": thres,
                         "experiment": name, **stats_f})

        print(f"  thres={thres:.2f} done")

    results = pd.DataFrame(rows)

    # ── Summary: mean DEGs per experiment ──
    print("\n" + "=" * 90)
    print("MEAN TREATED DEGs PER EXPERIMENT (across 4 experiments)")
    print("=" * 90)
    summary = results.groupby(["mode", "threshold"]).agg(
        mean_treat_det=("treat_det", "mean"),
        mean_n_genes=("n_genes", "mean"),
    ).reset_index()
    modes = ["perexp_nofilter", "perexp_filtered", "pooled_nofilter", "pooled_filtered"]
    pivot = summary.pivot(index="threshold", columns="mode", values="mean_treat_det")
    pivot = pivot[[c for c in modes if c in pivot.columns]]
    print(pivot.to_string(float_format=lambda x: f"{x:.0f}"))

    # Gene counts
    print("\n" + "=" * 90)
    print("MEAN GENE COUNT PER EXPERIMENT (input to binarization)")
    print("=" * 90)
    pivot_g = summary.pivot(index="threshold", columns="mode", values="mean_n_genes")
    pivot_g = pivot_g[[c for c in modes if c in pivot_g.columns]]
    print(pivot_g.iloc[:1].to_string(float_format=lambda x: f"{x:.0f}"))

    # ── Per-experiment detail at key thresholds ──
    print("\n" + "=" * 90)
    print("PER-EXPERIMENT DETAIL (treat_det) at key thresholds")
    print("=" * 90)
    for thres in [0.05, 0.10, 0.20]:
        sub = results[results["threshold"] == thres]
        print(f"\n--- threshold={thres} ---")
        pivot_e = sub.pivot(index="experiment", columns="mode", values="treat_det")
        pivot_e = pivot_e[[c for c in modes if c in pivot_e.columns]]
        print(pivot_e.to_string())

    out_path = DATA_DIR / "binarization_filter_comparison.csv"
    results.to_csv(out_path, index=False)
    print(f"\nFull results saved to: {out_path}")


if __name__ == "__main__":
    print("Binarization filter comparison: per-exp vs pooled, nofilter vs filtered")
    print(f"Thresholds: {THRESHOLDS}")
    print()
    run()
