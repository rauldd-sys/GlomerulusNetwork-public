"""Collect the signfix PKN x binarization sweep into solvability matrices (Stage 4c).

Walks every (cell, PKN, binmode) sweep's results/, maps each result to its zeta and
outcome, and renders one solvability heatmap per cell (rows = 18 PKNs, columns =
19 zeta within each of the 5 binmode panels). Safe to run repeatedly while the sweep
is still running — un-finished cells show as PENDING.

Outputs (under --out-dir, default condor_sweep/signfix_matrix/report):
  SOLVABILITY_LONG.tsv     one row per (cell, pkn, binmode, zeta, outcome)
  solvability_<cell>.png   heatmap per cell
  SUMMARY.txt              completion + outcome tallies

Run:
    python src/03_network_inference/collect_sweep_matrix.py
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap, BoundaryNorm

INDEX = Path("/users/biocomp/duran/src/condor_sweep/signfix_matrix/SWEEP_MATRIX_INDEX.tsv")
SWEEP_JOBS = Path("/users/biocomp/duran/src/condor_sweep/sweep_jobs")
ZETA_GRID = [round(0.01 + 0.005 * i, 3) for i in range(19)]
BINMODES = ["raw", "combatseq", "uq", "uqlog", "uqcombat"]
# PKN row order (compact stems without FDR tag, x2 for FDR005/001)
PKN_ORDER = [f"{s}_{f}" for s in [
    "raw_spearman_perexp", "combatseq_spearman_perexp",
    "raw_pearson_perexp", "rawlog2_pearson_perexp",
    "combatseq_pearson_perexp", "combatseqlog2_pearson_perexp",
    "uqcombat_pearson_pooled", "uqcombat_pearson_perexp", "uqlog_pearson_pooled",
] for f in ("FDR005", "FDR001")]

# outcome -> category code (order = colormap order)
CATS = ["PENDING", "SOLVED", "DEGENERATE", "NO_SOLUTION", "TIMEOUT", "MEMORY", "ERROR"]
CODE = {c: i for i, c in enumerate(CATS)}
COLORS = ["#dddddd", "#2ca02c", "#98df8a", "#d62728", "#9467bd", "#8c564b", "#111111"]


def classify(outcome: str) -> str:
    o = (outcome or "").upper()
    if o in ("SUCCESS", "SOLVED"):
        return "SOLVED"
    if "DEGEN" in o:
        return "DEGENERATE"
    if o == "NO_SOLUTION":
        return "NO_SOLUTION"
    if "TIMEOUT" in o or "GROUNDING" in o:
        return "TIMEOUT"
    if "MEM" in o:
        return "MEMORY"
    if o:
        return "ERROR"
    return "PENDING"


def collect() -> pd.DataFrame:
    idx = pd.read_csv(INDEX, sep="\t")
    rows = []
    for _, r in idx.iterrows():
        res_dir = SWEEP_JOBS / r["sweep_name"] / "results"
        best = {}  # zeta -> category (keep most-informative if duplicates)
        for jf in res_dir.glob("result_*.json"):
            try:
                d = json.loads(jf.read_text())
            except Exception:
                continue
            z = d.get("params", {}).get("bin_threshold")
            cat = classify(d.get("outcome"))
            if z is None:
                continue
            # prefer a definitive result over a re-run PENDING
            if z not in best or best[z] == "PENDING":
                best[z] = cat
        for z in ZETA_GRID:
            rows.append((r["cell"], r["pkn"], r["binmode"], z, best.get(z, "PENDING")))
    return pd.DataFrame(rows, columns=["cell", "pkn", "binmode", "zeta", "outcome"])


def heatmap(df: pd.DataFrame, cell: str, out_png: Path):
    sub = df[df["cell"] == cell]
    cmap = ListedColormap(COLORS)
    norm = BoundaryNorm(np.arange(len(CATS) + 1) - 0.5, len(CATS))
    fig, axes = plt.subplots(1, len(BINMODES), figsize=(len(BINMODES) * 4.2, 7.5),
                             sharey=True)
    for ax, bm in zip(axes, BINMODES):
        mat = np.full((len(PKN_ORDER), len(ZETA_GRID)), CODE["PENDING"], dtype=int)
        s = sub[sub["binmode"] == bm]
        pos = {p: i for i, p in enumerate(PKN_ORDER)}
        zpos = {z: i for i, z in enumerate(ZETA_GRID)}
        for _, r in s.iterrows():
            if r["pkn"] in pos and r["zeta"] in zpos:
                mat[pos[r["pkn"]], zpos[r["zeta"]]] = CODE[r["outcome"]]
        ax.imshow(mat, aspect="auto", cmap=cmap, norm=norm)
        ax.set_title(f"bin={bm}", fontsize=10)
        ax.set_xticks(range(0, len(ZETA_GRID), 3))
        ax.set_xticklabels([ZETA_GRID[i] for i in range(0, len(ZETA_GRID), 3)],
                           fontsize=7, rotation=90)
        ax.set_xlabel("ζ", fontsize=9)
    axes[0].set_yticks(range(len(PKN_ORDER)))
    axes[0].set_yticklabels(PKN_ORDER, fontsize=7)
    handles = [plt.Rectangle((0, 0), 1, 1, color=COLORS[CODE[c]]) for c in CATS]
    fig.legend(handles, CATS, loc="lower center", ncol=len(CATS), fontsize=8,
               frameon=False, bbox_to_anchor=(0.5, -0.02))
    fig.suptitle(f"Solvability matrix — {cell}  (18 PKN × 5 binmode × 19 ζ)", fontsize=12)
    fig.tight_layout(rect=(0, 0.02, 1, 0.97))
    fig.savefig(out_png, dpi=130, bbox_inches="tight")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", type=Path,
                    default=Path("/users/biocomp/duran/src/condor_sweep/signfix_matrix/report"))
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    df = collect()
    df.to_csv(args.out_dir / "SOLVABILITY_LONG.tsv", sep="\t", index=False)

    lines = []
    total = len(df)
    done = (df["outcome"] != "PENDING").sum()
    lines.append(f"Completion: {done}/{total} cells ({100 * done / total:.1f}%)\n")
    lines.append("Outcome tallies (overall):")
    lines.append(df["outcome"].value_counts().to_string())
    for cell in ("pod", "pec"):
        c = df[df["cell"] == cell]
        solved = (c["outcome"].isin(["SOLVED", "DEGENERATE"])).sum()
        lines.append(f"\n{cell}: {(c['outcome'] != 'PENDING').sum()}/{len(c)} done, "
                     f"{solved} solved")
        heatmap(df, cell, args.out_dir / f"solvability_{cell}.png")
    (args.out_dir / "SUMMARY.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"\nHeatmaps + TSV -> {args.out_dir}")


if __name__ == "__main__":
    main()
