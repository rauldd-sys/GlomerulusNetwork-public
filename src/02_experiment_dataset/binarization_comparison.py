#!/usr/bin/env python3
"""Compare binarization outcomes across modes and thresholds.

Modes tested:
  1. Raw counts — per-experiment binarization
  2. Raw counts — pooled binarization
  3. ComBat-seq counts — per-experiment binarization
  4. ComBat-seq counts — pooled binarization

For each mode × threshold, reports the number of determinate genes
(up + down) after NORDic's qnorm → [0,1] → threshold pipeline,
followed by majority-vote replicate collapse.

Usage:
    python binarization_comparison.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from qnorm import quantile_normalize as qnm

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = PROJECT_ROOT / "data" / "podocyte_data"

RAW_DIR = DATA_DIR / "raw_counts_split"
COMBAT_DIR = DATA_DIR / "combatseq_counts"

EXPERIMENTS = {
    "VASN_KD": {
        "file": "NGS21-103_PARCC.csv",
        "ctrl": ["Scramble_1", "Scramble_3", "Scramble_4"],
        "treat": ["SH.Vasn_1", "SH.Vasn_2", "SH.Vasn_3"],
    },
    "LATS2_OE": {
        "file": "GSE114987_LATS2.csv",
        "ctrl": ["GSM3161972", "GSM3161973", "GSM3161974", "GSM3161975"],
        "treat": ["GSM3161976", "GSM3161977", "GSM3161978", "GSM3161979"],
    },
    "RARRES1_OE": {
        "file": "GSE151484_RARRES1_OE.csv",
        "ctrl": ["GSM4579271", "GSM4579272", "GSM4579273"],
        "treat": ["GSM4579274", "GSM4579275", "GSM4579276"],
    },
    "GPR124_OE": {
        "file": "GSE280773_GPR124.csv",
        "ctrl": ["NC-C1", "NC-C2", "NC-C3"],
        "treat": ["OE-C1", "OE-C2", "OE-C3"],
    },
}

THRESHOLDS = [0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10,
              0.15, 0.20, 0.25, 0.30, 0.40, 0.50]


# ── helpers ─────────────────────────────────────────────────────────

def load_experiment(counts_dir: Path, exp: dict) -> pd.DataFrame:
    """Load a per-experiment CSV (NORDic format with 5 metadata rows)."""
    path = counts_dir / exp["file"]
    df = pd.read_csv(path, index_col=0)
    # Drop NORDic metadata rows
    meta_labels = {"annotation", "perturbed", "perturbation", "cell_line", "sigid"}
    df = df.loc[~df.index.isin(meta_labels)]
    df = df.apply(pd.to_numeric, errors="coerce")
    samples = exp["ctrl"] + exp["treat"]
    return df[samples]


def binarize(data: pd.DataFrame, thres: float) -> pd.DataFrame:
    """NORDic-identical binarization: qnorm → [0,1] min-max → threshold."""
    sigs = qnm(data, axis=1, ncpus=1)
    row_min = sigs.min(axis=1)
    sigs = sigs.sub(row_min, axis=0)
    row_max = sigs.max(axis=1)
    # Avoid division by zero (constant genes)
    row_max = row_max.replace(0, np.nan)
    sigs = sigs.div(row_max, axis=0)
    out = sigs.copy()
    out[sigs < thres] = 0
    out[sigs > 1 - thres] = 1
    out[(sigs >= thres) & (sigs <= 1 - thres)] = np.nan
    return out


def collapse_replicates(binary: pd.DataFrame, ctrl: list, treat: list,
                        min_det: int = 2) -> dict:
    """Majority-vote collapse: returns {up, down, undetermined} counts."""
    results = {}
    for label, cols in [("ctrl", ctrl), ("treat", treat)]:
        sub = binary[cols]
        n_det = sub.notna().sum(axis=1)
        enough = n_det >= min_det
        mean_val = sub.mean(axis=1, skipna=True)
        sig = pd.Series(np.nan, index=binary.index)
        sig[enough & (mean_val > 0.5)] = 1
        sig[enough & (mean_val < 0.5)] = 0
        results[label] = sig
    return results


def count_degs(collapsed: dict) -> dict:
    """Count up, down, undetermined genes in the treated signature."""
    treat = collapsed["treat"]
    up = int((treat == 1).sum())
    down = int((treat == 0).sum())
    undet = int(treat.isna().sum())
    return {"up": up, "down": down, "det": up + down, "undet": undet}


# ── main ────────────────────────────────────────────────────────────

def run_comparison():
    rows = []

    for mode_label, counts_dir in [("raw", RAW_DIR), ("combatseq", COMBAT_DIR)]:
        # Load all experiments
        exp_frames = {}
        for name, cfg in EXPERIMENTS.items():
            exp_frames[name] = load_experiment(counts_dir, cfg)

        for thres in THRESHOLDS:
            # ── Per-experiment binarization ──
            for name, cfg in EXPERIMENTS.items():
                df = exp_frames[name]
                binary = binarize(df, thres)
                collapsed = collapse_replicates(binary, cfg["ctrl"], cfg["treat"])
                stats = count_degs(collapsed)
                rows.append({
                    "mode": f"{mode_label}_perexp",
                    "threshold": thres,
                    "experiment": name,
                    **stats,
                })

            # ── Pooled binarization ──
            # Concatenate all experiments into one matrix
            frames = []
            for name, cfg in EXPERIMENTS.items():
                df = exp_frames[name].copy()
                df.columns = [f"{name}__{c}" for c in df.columns]
                frames.append(df)
            pooled = pd.concat(frames, axis=1, join="outer").fillna(0)
            binary_pooled = binarize(pooled, thres)

            for name, cfg in EXPERIMENTS.items():
                ctrl_cols = [f"{name}__{c}" for c in cfg["ctrl"]]
                treat_cols = [f"{name}__{c}" for c in cfg["treat"]]
                collapsed = collapse_replicates(
                    binary_pooled, ctrl_cols, treat_cols
                )
                stats = count_degs(collapsed)
                rows.append({
                    "mode": f"{mode_label}_pooled",
                    "threshold": thres,
                    "experiment": name,
                    **stats,
                })

            print(f"  {mode_label} thres={thres:.2f} done")

    results = pd.DataFrame(rows)

    # ── Summary table: total determinate DEGs across all experiments ──
    summary = (
        results.groupby(["mode", "threshold"])
        .agg(total_det=("det", "sum"), total_up=("up", "sum"),
             total_down=("down", "sum"), total_undet=("undet", "sum"))
        .reset_index()
    )

    print("\n" + "=" * 80)
    print("SUMMARY: Total determinate genes (across all 4 experiments)")
    print("=" * 80)

    pivot = summary.pivot(index="threshold", columns="mode", values="total_det")
    col_order = ["raw_perexp", "raw_pooled", "combatseq_perexp", "combatseq_pooled"]
    pivot = pivot[[c for c in col_order if c in pivot.columns]]
    print(pivot.to_string())

    # ── Per-experiment detail ──
    print("\n" + "=" * 80)
    print("PER-EXPERIMENT DETAIL")
    print("=" * 80)

    for name in EXPERIMENTS:
        exp_data = results[results["experiment"] == name]
        pivot_exp = exp_data.pivot(index="threshold", columns="mode", values="det")
        pivot_exp = pivot_exp[[c for c in col_order if c in pivot_exp.columns]]
        print(f"\n--- {name} ---")
        print(pivot_exp.to_string())

    # Save full results
    out_path = PROJECT_ROOT / "data" / "podocyte_data" / "binarization_comparison.csv"
    results.to_csv(out_path, index=False)
    print(f"\nFull results saved to: {out_path}")


if __name__ == "__main__":
    print("Binarization comparison: raw vs combatseq, per-exp vs pooled")
    print(f"Thresholds: {THRESHOLDS}")
    print()
    run_comparison()
