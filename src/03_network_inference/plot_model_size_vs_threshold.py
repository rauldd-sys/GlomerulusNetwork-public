#!/usr/bin/env python3
"""Inferred-network size vs ζ for the ACTUAL multi-experiment models.

Singles are positive controls (always solve) and are excluded. Multi-experiment
combos only solve in a narrow low-ζ band, so each is a short segment of 1-4 points.
Size = total edges in the generated solution.bnet. 2x2: cell × binarization,
points coloured by combo size (2/3/4-exp), connected where a combo spans >1 ζ.
Output: data/shared/model_size_vs_threshold.png
"""
from __future__ import annotations

import glob
import os
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
from matplotlib.lines import Line2D

REPO = Path("/import/pr_mending/Raul/GlomerulusNetwork")
SWEEPS = {
    ("raw", "POD"): "/projects/mending/Raul/Sweep_Podocyte/rawcounts_perexp_allzero_limit100",
    ("ComBat-seq", "POD"): "/projects/mending/Raul/Sweep_Podocyte/combatseq_perexp_allzero_limit100",
    ("raw", "PEC"): "/projects/mending/Raul/Sweep_PEC/pec_raw_perexp_allzero_limit100",
    ("ComBat-seq", "PEC"): "/projects/mending/Raul/Sweep_PEC/pec_combatseq_perexp_allzero_limit100",
}
ROWS, COLS = ["raw", "ComBat-seq"], ["POD", "PEC"]
SIZE_COLOR = {2: "#1f77b4", 3: "#ff7f0e", 4: "#2ca02c"}


def bnet_edges(f):
    e = 0
    for ln in open(f, errors="ignore"):
        if "," not in ln:
            continue
        _, rhs = ln.split(",", 1)
        e += len(set(re.findall(r"[A-Za-z_][A-Za-z0-9_]*", rhs)) - {"0", "1"})
    return e


def collect_multi(base):
    out = {}
    for d in glob.glob(f"{base}/*_STRING0.5_*"):
        name = os.path.basename(d)
        combo = name.split("_STRING")[0]
        if "+" not in combo:                    # multi-exp only
            continue
        m = re.search(r"_bin([0-9.]+)_maxcl", name)
        sb = os.path.join(d, "solution.bnet")
        if not m or not os.path.exists(sb):
            continue
        out.setdefault(combo, []).append((float(m.group(1)), bnet_edges(sb)))
    return {c: sorted(v) for c, v in out.items()}


def main():
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5), sharex=True)
    for i, row in enumerate(ROWS):
        for j, col in enumerate(COLS):
            ax = axes[i][j]
            data = collect_multi(SWEEPS[(row, col)])
            for combo, pts in sorted(data.items(), key=lambda kv: kv[0].count("+")):
                sz = combo.count("+") + 1
                c = SIZE_COLOR.get(sz, "gray")
                xs = [t for t, e in pts]
                ys = [e for t, e in pts]
                ax.plot(xs, ys, "-o" if len(pts) > 1 else "o", ms=6, lw=1.4,
                        color=c, alpha=0.8)
            ax.set_xscale("log")
            ax.set_xticks([0.01, 0.025, 0.05, 0.1])
            ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
            ax.tick_params(axis="x", labelsize=8)
            ax.grid(alpha=0.25)
            ax.set_title(f"{col} — {row} counts", fontsize=11, fontweight="bold")
            if j == 0:
                ax.set_ylabel("Inferred network size\n(edges in solution.bnet)", fontsize=9)
            if i == 1:
                ax.set_xlabel(r"Binarization threshold $\zeta$ (log)", fontsize=10)
    handles = [Line2D([], [], marker="o", ls="-", color=SIZE_COLOR[s],
                      label=f"{s}-experiment model") for s in (2, 3, 4)]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=10,
               bbox_to_anchor=(0.5, -0.02))
    fig.suptitle("Inferred size of the actual multi-experiment models vs ζ\n"
                 "models solve only in a narrow low-ζ band · STRING=0.5 · "
                 "edges in solution.bnet",
                 fontsize=13, fontweight="bold")
    fig.tight_layout(rect=(0, 0.03, 1, 0.95))
    out = REPO / "data" / "shared" / "model_size_vs_threshold.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
