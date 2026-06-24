#!/usr/bin/env python3
"""Compute adaptive independent filter thresholds per experiment.

Uses the L-method (knee detection) on the binarization DEG curve
to find the mean-count threshold where dropout noise ends and real
signal begins.  Outputs a JSON dict suitable for sweep configs.

Usage:
    python compute_independent_filter.py
    python compute_independent_filter.py --ref-bin-threshold 0.05
    python compute_independent_filter.py --output thresholds.json
"""

from __future__ import annotations

import argparse
import json
import sys
import warnings
from pathlib import Path

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from glomerulus.orchestration import (  # noqa: E402
    _load_exp_matrix,
    _binarize_one,
    find_independent_filter_threshold,
)
from glomerulus.collapse import collapse_signature  # noqa: E402

import importlib

# Per-cell-type config: maps --cell to (config module, data subdir).
CELL_CONFIGS = {
    "podocyte": ("glomerulus.configs.podocyte", "podocyte_data"),
    "pec": ("glomerulus.configs.pec", "pec_data"),
}


def load_cell(cell: str):
    """Return (DATA_DIR, COMBAT_DIR, EXPERIMENTS) for a cell type.

    EXPERIMENTS is reduced to the subset compute uses (file basename + n_control).
    """
    mod_name, data_sub = CELL_CONFIGS[cell]
    mod = importlib.import_module(mod_name)
    data_dir = PROJECT_ROOT / "data" / data_sub
    experiments = {
        name: {"file": cfg["file"], "n_control": cfg["n_control"]}
        for name, cfg in mod.EXPERIMENTS.items()
    }
    return data_dir, data_dir / "combatseq_counts", experiments


def compute_deg_curve(df, ctrl_cols, treat_cols, bin_threshold, thresholds):
    mean_counts = df.mean(axis=1)
    degs = []
    for t in thresholds:
        filt = df.loc[mean_counts >= t] if t > 0 else df.loc[df.sum(axis=1) > 0]
        if filt.empty:
            degs.append(0)
            continue
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            binary = _binarize_one(filt, threshold=bin_threshold)
        treat_sig = collapse_signature(binary, treat_cols)
        degs.append(int(treat_sig.notna().sum()))
    return degs


def plot_diagnostics(results: dict, output_path: Path, ref_bt: float):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, len(results), figsize=(5 * len(results), 5))
    if len(results) == 1:
        axes = [axes]

    for ax, (name, data) in zip(axes, results.items()):
        thresholds = data["thresholds"]
        degs = data["degs"]
        knee = data["knee"]

        ax.plot(thresholds, degs, "b-o", markersize=3, linewidth=1.5)
        ax.axvline(knee, color="red", linestyle="--", linewidth=2,
                   label=f"knee = {knee:.1f}")
        knee_idx = thresholds.index(knee) if knee in thresholds else 0
        if knee_idx < len(degs):
            ax.plot(knee, degs[knee_idx], "ro", markersize=10, zorder=5)
            ax.annotate(f"{degs[knee_idx]:,} DEGs",
                        (knee, degs[knee_idx]),
                        textcoords="offset points", xytext=(10, 10),
                        fontsize=9, fontweight="bold", color="red")

        ax.set_xlabel("Mean count threshold", fontsize=11)
        ax.set_ylabel("Treated DEGs", fontsize=11)
        ax.set_title(name, fontsize=13, fontweight="bold")
        ax.legend(fontsize=10)
        ax.grid(True, alpha=0.3)

    fig.suptitle(f"Independent filter knee detection (ref ζ={ref_bt})",
                 fontsize=14, fontweight="bold")
    fig.tight_layout()
    fig.savefig(output_path, dpi=150, bbox_inches="tight")
    print(f"Plot saved: {output_path}")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cell", choices=sorted(CELL_CONFIGS), default="podocyte")
    parser.add_argument("--counts-dir", type=Path, default=None)
    parser.add_argument("--ref-bin-threshold", type=float, default=0.10)
    parser.add_argument("--output", type=Path, default=None)
    parser.add_argument("--plot", type=Path, default=None)
    args = parser.parse_args()

    data_dir, combat_dir, EXPERIMENTS = load_cell(args.cell)
    if args.counts_dir is None:
        args.counts_dir = combat_dir
    if args.plot is None:
        args.plot = data_dir / "independent_filter_knees.png"

    candidate_thresholds = list(np.arange(0, 15, 0.5))
    thresholds_dict = {}
    plot_data = {}

    for name, cfg in EXPERIMENTS.items():
        df, ctrl, treated = _load_exp_matrix(name, cfg, args.counts_dir)
        print(f"{name}: {df.shape[0]} genes, {df.shape[1]} samples")

        knee = find_independent_filter_threshold(
            df, ctrl, treated,
            ref_bin_threshold=args.ref_bin_threshold,
            candidate_thresholds=candidate_thresholds,
        )
        thresholds_dict[name] = knee

        degs = compute_deg_curve(
            df, ctrl, treated, args.ref_bin_threshold, candidate_thresholds
        )
        plot_data[name] = {
            "thresholds": candidate_thresholds,
            "degs": degs,
            "knee": knee,
        }
        print(f"  → knee = {knee}, DEGs at knee = "
              f"{degs[candidate_thresholds.index(knee)] if knee in candidate_thresholds else '?'}")

    print()
    print("Thresholds JSON:")
    print(json.dumps(thresholds_dict, indent=2))

    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(thresholds_dict, indent=2))
        print(f"\nSaved: {args.output}")

    if args.plot:
        plot_diagnostics(plot_data, args.plot, args.ref_bin_threshold)


if __name__ == "__main__":
    main()
