#!/usr/bin/env python3
"""Plot current sweep results: solvability by threshold and combo size."""

from __future__ import annotations

import os
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

SWEEP_BASE = Path("/projects/mending/Raul/Sweep_49k_CombatSeq")
OUTPUT_DIR = Path("/projects/mending/Raul/GlomerulusNetwork/data/podocyte_data")

SWEEPS = {
    "perexp_filtered": "combatseq_49k_zerofilter_perexp_limit100",
    "pooled_filtered": "combatseq_49k_zerofilter_pooled_limit100",
    "perexp_nofilter": "perexp_lowbin_trial",
    "pooled_nofilter": "trial_limit1",
}

LABELS = {
    "perexp_filtered": "Per-exp + zero filter (new)",
    "pooled_filtered": "Pooled + NaN mask (new)",
    "perexp_nofilter": "Per-exp, no filter (prev)",
    "pooled_nofilter": "Pooled, no filter (prev)",
}
COLORS = {
    "perexp_filtered": "#2ca02c",
    "pooled_filtered": "#1f77b4",
    "perexp_nofilter": "#d62728",
    "pooled_nofilter": "#ff7f0e",
}
STYLES = {
    "perexp_filtered": "-",
    "pooled_filtered": "-",
    "perexp_nofilter": "--",
    "pooled_nofilter": "--",
}


def parse_sweep(sweep_dir: Path) -> list[dict]:
    results = []
    if not sweep_dir.exists():
        return results
    for d in sorted(os.listdir(sweep_dir)):
        dp = sweep_dir / d
        if not dp.is_dir():
            continue
        parts = d.rsplit("_STRING", 1)
        if len(parts) < 2:
            continue
        exps = parts[0]
        string_score = parts[1].split("_")[0]
        bin_thres = d.split("_bin")[1].split("_")[0] if "_bin" in d else "?"
        n_exps = len(exps.split("+"))

        log_path = dp / "out.log"
        outcome = "PENDING"
        if log_path.exists():
            log = log_path.read_text()
            if "No solution found" in log:
                outcome = "NO_SOLUTION"
            elif (dp / "solution.bnet").exists() and (dp / "solution.bnet").stat().st_size > 10:
                outcome = "SOLVED"
            elif "100%" in log:
                outcome = "DEGENERATE"
            else:
                outcome = "RUNNING"

        results.append({
            "exps": exps, "n_exps": n_exps, "string": string_score,
            "bin": float(bin_thres), "outcome": outcome,
        })
    return results


def plot_by_threshold(all_results: dict, out_path: Path):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6))

    for sweep_key in ["perexp_filtered", "pooled_filtered", "perexp_nofilter", "pooled_nofilter"]:
        results = all_results.get(sweep_key, [])
        done = [r for r in results if r["outcome"] in ("SOLVED", "NO_SOLUTION", "DEGENERATE")]
        if not done:
            continue

        thresholds = sorted(set(r["bin"] for r in done))
        solve_rates = []
        solve_counts = []
        for t in thresholds:
            sub = [r for r in done if r["bin"] == t]
            solved = sum(1 for r in sub if r["outcome"] == "SOLVED")
            solve_rates.append(solved / len(sub) * 100 if sub else 0)
            solve_counts.append(solved)

        ax1.plot(thresholds, solve_rates, label=LABELS[sweep_key],
                 color=COLORS[sweep_key], linestyle=STYLES[sweep_key],
                 linewidth=2.5, marker="o", markersize=5)
        ax2.plot(thresholds, solve_counts, label=LABELS[sweep_key],
                 color=COLORS[sweep_key], linestyle=STYLES[sweep_key],
                 linewidth=2.5, marker="o", markersize=5)

    ax1.set_ylabel("Solve rate (%)", fontsize=12)
    ax1.set_title("Solve rate by threshold", fontsize=13, fontweight="bold")
    ax2.set_ylabel("Solved jobs (count)", fontsize=12)
    ax2.set_title("Solved jobs by threshold", fontsize=13, fontweight="bold")

    for ax in (ax1, ax2):
        ax.set_xlabel("Binarization threshold (ζ)", fontsize=12)
        ax.legend(fontsize=9)
        ax.grid(True, alpha=0.3)
        ax.set_xlim(-0.01, 0.55)

    fig.suptitle("Sweep solvability: zero-gene filter comparison\n"
                 "ComBat-seq 49k genes, limit=100, connected=true, STRING 0.5+0.6",
                 fontsize=14, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"Saved: {out_path}")
    plt.close(fig)


def plot_by_combo(all_results: dict, out_path: Path):
    fig, axes = plt.subplots(1, 2, figsize=(16, 6))

    for ax, sweep_pair, title in [
        (axes[0], ["perexp_filtered", "perexp_nofilter"], "Per-experiment binarization"),
        (axes[1], ["pooled_filtered", "pooled_nofilter"], "Pooled binarization"),
    ]:
        for sweep_key in sweep_pair:
            results = all_results.get(sweep_key, [])
            done = [r for r in results if r["outcome"] in ("SOLVED", "NO_SOLUTION", "DEGENERATE")]
            if not done:
                continue

            combo_sizes = sorted(set(r["n_exps"] for r in done))
            solve_rates = []
            for n in combo_sizes:
                sub = [r for r in done if r["n_exps"] == n]
                solved = sum(1 for r in sub if r["outcome"] == "SOLVED")
                solve_rates.append(solved / len(sub) * 100 if sub else 0)

            ax.bar([x + (0.35 if "nofilter" in sweep_key else 0) for x in combo_sizes],
                   solve_rates, width=0.35,
                   label=LABELS[sweep_key], color=COLORS[sweep_key], alpha=0.85)

        ax.set_xlabel("Experiment combo size", fontsize=12)
        ax.set_ylabel("Solve rate (%)", fontsize=12)
        ax.set_title(title, fontsize=13, fontweight="bold")
        ax.set_xticks([1, 1.35, 2, 2.35, 3, 3.35, 4, 4.35])
        ax.set_xticklabels(["1", "", "2", "", "3", "", "4", ""], fontsize=10)
        ax.legend(fontsize=9)
        ax.grid(True, axis="y", alpha=0.3)

    fig.suptitle("Solve rate by experiment combo size\n"
                 "ComBat-seq 49k genes, limit=100, all thresholds combined",
                 fontsize=14, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"Saved: {out_path}")
    plt.close(fig)


def plot_heatmap(all_results: dict, out_path: Path):
    fig, axes = plt.subplots(1, 2, figsize=(16, 7))

    for ax, sweep_key, title in [
        (axes[0], "perexp_filtered", "Per-exp + zero filter"),
        (axes[1], "pooled_filtered", "Pooled + NaN mask"),
    ]:
        results = all_results.get(sweep_key, [])
        done = [r for r in results if r["outcome"] in ("SOLVED", "NO_SOLUTION", "DEGENERATE")]
        if not done:
            ax.text(0.5, 0.5, "No data yet", ha="center", va="center", fontsize=14)
            ax.set_title(title)
            continue

        thresholds = sorted(set(r["bin"] for r in done))
        combo_sizes = sorted(set(r["n_exps"] for r in done))

        grid = np.full((len(combo_sizes), len(thresholds)), np.nan)
        for i, n in enumerate(combo_sizes):
            for j, t in enumerate(thresholds):
                sub = [r for r in done if r["n_exps"] == n and r["bin"] == t]
                if sub:
                    solved = sum(1 for r in sub if r["outcome"] == "SOLVED")
                    grid[i, j] = solved / len(sub) * 100

        im = ax.imshow(grid, aspect="auto", cmap="RdYlGn", vmin=0, vmax=100,
                       interpolation="nearest")
        ax.set_xticks(range(len(thresholds)))
        ax.set_xticklabels([f"{t:.3g}" for t in thresholds], rotation=45, fontsize=9)
        ax.set_yticks(range(len(combo_sizes)))
        ax.set_yticklabels([f"{n}-exp" for n in combo_sizes], fontsize=11)
        ax.set_xlabel("Threshold (ζ)", fontsize=11)
        ax.set_title(title, fontsize=13, fontweight="bold")

        for i in range(len(combo_sizes)):
            for j in range(len(thresholds)):
                if not np.isnan(grid[i, j]):
                    sub = [r for r in done if r["n_exps"] == combo_sizes[i] and r["bin"] == thresholds[j]]
                    solved = sum(1 for r in sub if r["outcome"] == "SOLVED")
                    total = len(sub)
                    color = "white" if grid[i, j] < 50 else "black"
                    ax.text(j, i, f"{solved}/{total}", ha="center", va="center",
                            fontsize=8, color=color, fontweight="bold")

        fig.colorbar(im, ax=ax, label="Solve rate (%)", shrink=0.8)

    fig.suptitle("Solvability heatmap: combo size × threshold\n"
                 "ComBat-seq 49k, limit=100, connected=true",
                 fontsize=14, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"Saved: {out_path}")
    plt.close(fig)


def print_summary(all_results: dict):
    for sweep_key in ["perexp_filtered", "pooled_filtered"]:
        results = all_results.get(sweep_key, [])
        done = [r for r in results if r["outcome"] in ("SOLVED", "NO_SOLUTION", "DEGENERATE")]
        pending = len(results) - len(done)
        c = Counter(r["outcome"] for r in done)
        print(f"\n{LABELS[sweep_key]}:")
        print(f"  Done: {len(done)}/{len(results)} | "
              f"SOLVED: {c.get('SOLVED',0)} | NO_SOL: {c.get('NO_SOLUTION',0)} | "
              f"DEGEN: {c.get('DEGENERATE',0)} | Pending: {pending}")


if __name__ == "__main__":
    all_results = {}
    for key, dirname in SWEEPS.items():
        all_results[key] = parse_sweep(SWEEP_BASE / dirname)
        n = len(all_results[key])
        done = sum(1 for r in all_results[key] if r["outcome"] in ("SOLVED", "NO_SOLUTION", "DEGENERATE"))
        print(f"{key}: {done}/{n} done")

    print_summary(all_results)
    print()

    plot_by_threshold(all_results, OUTPUT_DIR / "sweep_solvability_by_threshold.png")
    plot_by_combo(all_results, OUTPUT_DIR / "sweep_solvability_by_combo.png")
    plot_heatmap(all_results, OUTPUT_DIR / "sweep_solvability_heatmap.png")
