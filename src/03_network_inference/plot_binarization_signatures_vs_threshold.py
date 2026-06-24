#!/usr/bin/env python3
"""Composite: how the binarization threshold ζ shapes the NORDic signatures.

Raw counts · per-experiment binarization · Fisher FDR005 podocyte PKN (the
rawcounts_perexp_allzero sweep, full 4-experiment combo). One heatmap per ζ in
{0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5}; rows = genes (shared order), columns =
the 8 signature vectors (control-init + perturbed for each experiment).
OFF=0 (blue), ON=1 (red), undetermined=NaN (light grey). As ζ rises the matrix
fills from mostly-NaN to mostly-determinate.

Output: data/podocyte_data/binarization_signatures_vs_threshold.png
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

SWEEP = Path("/import/pr_mending/Raul/Sweep_Podocyte/rawcounts_perexp_allzero_limit100")
COMBO = "GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD"
OUT = Path("/projects/mending/Raul/GlomerulusNetwork/data/podocyte_data/binarization_signatures_vs_threshold.png")
ZETAS = [0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5]

# NaN -> 0 (grey), OFF -> 1 (red), ON -> 2 (green)  [NORDic colour convention]
CMAP = ListedColormap(["#e8e8e8", "#c0392b", "#2ca02c"])
COL_LABELS = {
    "initial_Pod4": "GPR124 init", "GPR124_OE_Pod4": "GPR124 OE",
    "initial_Pod2": "LATS2 init", "LATS2_OE_Pod2": "LATS2 OE",
    "initial_Pod3": "RARRES1 init", "RARRES1_OE_Pod3": "RARRES1 OE",
    "initial_Pod1": "VASN init", "VASN_KD_Pod1": "VASN KD",
}
LEGEND = [
    Patch(facecolor="#2ca02c", edgecolor="k", label="ON (1)"),
    Patch(facecolor="#c0392b", edgecolor="k", label="OFF (0)"),
    Patch(facecolor="#e8e8e8", edgecolor="k", label="undetermined (NaN)"),
]


def sig_path(z):
    bt = f"{z:g}"
    d = SWEEP / f"{COMBO}_STRING0.5_bin{bt}_maxcl3_seed123456"
    hits = list(d.glob(f"SIGNATURES_*binthres={bt}_*.csv"))
    if not hits:
        raise FileNotFoundError(f"no SIGNATURES for ζ={z} in {d}")
    return hits[0]


def load(z):
    df = pd.read_csv(sig_path(z), index_col=0)
    df = df.apply(pd.to_numeric, errors="coerce")
    cols = [c for c in COL_LABELS if c in df.columns] or list(df.columns)
    return df[cols]


def main():
    mats = {z: load(z) for z in ZETAS}
    genes = mats[ZETAS[0]].index
    cols = mats[ZETAS[0]].columns

    # shared gene order: by total determinate cells across all ζ (descending),
    # so always-determinate genes sit at the top and the fill grows downward.
    det = sum(mats[z].notna().sum(axis=1) for z in ZETAS)
    # tie-break by ζ=0.5 pattern so blocks are coherent
    order = det.sort_values(ascending=False, kind="mergesort").index
    n_genes = len(order)

    fig, axes = plt.subplots(1, len(ZETAS), figsize=(2.05 * len(ZETAS), 8.2),
                             sharey=True)
    for ax, z in zip(axes, ZETAS):
        m = mats[z].reindex(order)
        # encode: NaN->0, 0->1, 1->2
        code = np.where(m.isna(), 0, np.where(m.values == 1, 2, 1))
        ax.imshow(code, aspect="auto", cmap=CMAP, vmin=0, vmax=2,
                  interpolation="nearest")
        pct = 100.0 * np.isfinite(m.values).sum() / m.size
        ax.set_title(f"ζ = {z:g}\n{pct:.0f}% determinate", fontsize=10,
                     fontweight="bold")
        ax.set_xticks(range(len(cols)))
        ax.set_xticklabels([COL_LABELS.get(c, c) for c in cols], rotation=90,
                           fontsize=6.5)
        ax.set_xticks(np.arange(-0.5, len(cols), 1), minor=True)
        ax.grid(which="minor", axis="x", color="white", linewidth=0.6)
        ax.tick_params(which="minor", length=0)

    axes[0].set_ylabel(f"{n_genes:,} genes (shared order, by determinacy)",
                       fontsize=10)
    axes[0].set_yticks([])

    fig.suptitle("Binarization signatures vs threshold ζ — "
                 "raw counts, per-experiment (podocyte)",
                 fontsize=13, fontweight="bold", y=1.005)
    fig.legend(handles=LEGEND, loc="lower center", ncol=3, frameon=False,
               fontsize=10, bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.03, 1, 0.97))
    fig.savefig(OUT, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {OUT}")
    for z in ZETAS:
        m = mats[z]
        print(f"  ζ={z:g}: {100*np.isfinite(m.values).sum()/m.size:.1f}% determinate")


if __name__ == "__main__":
    main()
