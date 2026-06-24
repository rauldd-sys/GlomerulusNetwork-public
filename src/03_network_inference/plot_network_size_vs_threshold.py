#!/usr/bin/env python3
"""Inferred-network size vs binarization threshold ζ, per cell type × binarization.

Size = total edges in the generated solution.bnet (the actual inferred Boolean
network), counted as the distinct regulators summed over every target. Node count
is constant across ζ (the network always spans the full PKN gene set), so edges is
the only size that varies. Single-experiment runs solve at every threshold, giving
the full curve; empirically the network gets SPARSER (fewer edges) as ζ rises.

2x2 small multiples: rows = binarization (raw / ComBat-seq), cols = cell (POD / PEC).
Thin line per experiment + a bold median-across-experiments trend.
Output: data/shared/network_size_vs_threshold.png
"""
from __future__ import annotations

import glob
import os
import re
import statistics
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker

REPO = Path("/import/pr_mending/Raul/GlomerulusNetwork")

SWEEPS = {
    ("raw", "POD"): "/projects/mending/Raul/Sweep_Podocyte/rawcounts_perexp_allzero_limit100",
    ("ComBat-seq", "POD"): "/projects/mending/Raul/Sweep_Podocyte/combatseq_perexp_allzero_limit100",
    ("raw", "PEC"): "/projects/mending/Raul/Sweep_PEC/pec_raw_perexp_allzero_limit100",
    ("ComBat-seq", "PEC"): "/projects/mending/Raul/Sweep_PEC/pec_combatseq_perexp_allzero_limit100",
}
ROWS = ["raw", "ComBat-seq"]
COLS = ["POD", "PEC"]

LABELS = {"GPR124_OE": "GPR124", "LATS2_OE": "LATS2", "RARRES1_OE": "RARRES1",
          "VASN_KD": "VASN", "PEC_EGFR_OE": "EGFR", "PEC_TGFB1_OE": "TGFB1"}
COLORS = {"GPR124": "#1f77b4", "LATS2": "#ff7f0e", "RARRES1": "#2ca02c",
          "VASN": "#d62728", "EGFR": "#1f77b4", "TGFB1": "#ff7f0e"}


def bnet_edges(f):
    """Total edges = distinct regulators summed over every target line."""
    e = 0
    for ln in open(f, errors="ignore"):
        if "," not in ln:
            continue
        _, rhs = ln.split(",", 1)
        regs = set(re.findall(r"[A-Za-z_][A-Za-z0-9_]*", rhs)) - {"0", "1"}
        e += len(regs)
    return e


def collect(base):
    """single-exp combo -> sorted [(threshold, edges)] from each run's solution.bnet."""
    out = {}
    for d in glob.glob(f"{base}/*_STRING0.5_*"):
        name = os.path.basename(d)
        combo = name.split("_STRING")[0]
        if "+" in combo:                       # singles only (full ζ sweep)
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
            data = collect(SWEEPS[(row, col)])
            by_thr = {}
            for combo, pts in sorted(data.items()):
                lab = LABELS.get(combo, combo)
                xs = [t for t, e in pts]
                ys = [e for t, e in pts]
                ax.plot(xs, ys, "-o", ms=3.5, lw=1.3, alpha=0.65,
                        color=COLORS.get(lab, "gray"), label=lab)
                for t, e in pts:
                    by_thr.setdefault(t, []).append(e)
            # bold median-across-experiments trend (robust to single-run noise)
            mx = sorted(by_thr)
            ax.plot(mx, [statistics.median(by_thr[t]) for t in mx], "k--",
                    lw=2.4, zorder=5, label="median")
            ax.set_xscale("log")
            ax.set_xticks([0.01, 0.025, 0.05, 0.1, 0.2, 0.3, 0.5])
            ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
            ax.tick_params(axis="x", labelsize=8)
            ax.grid(alpha=0.25)
            ax.legend(fontsize=8, frameon=False, ncol=2)
            ax.set_title(f"{col} — {row} counts", fontsize=11, fontweight="bold")
            if j == 0:
                ax.set_ylabel("Inferred network size\n(edges in solution.bnet)", fontsize=9)
            if i == 1:
                ax.set_xlabel(r"Binarization threshold $\zeta$ (log)", fontsize=10)

    fig.suptitle("Inferred network gets sparser as binarization threshold rises\n"
                 "single-experiment runs · STRING=0.5 · edges in the generated "
                 "solution.bnet (nodes constant = full PKN)",
                 fontsize=13, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    out = REPO / "data" / "shared" / "network_size_vs_threshold.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
