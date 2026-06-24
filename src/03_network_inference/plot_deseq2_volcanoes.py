#!/usr/bin/env python3
"""Journal-quality DESeq2 volcano plots, one panel per experiment, per cell type.

Matches the requested style: 5-category colouring
  NO / UP / UP & DE / DOWN / DOWN & DE
with dotted threshold lines (|log2FC| > 1.5, padj < 0.05 — the thesis DEG cutoffs,
so the "& DE" points are exactly the genes in the per-experiment DEG tables) and
the top-10 most significant DE genes labelled.

Reads each experiment's DESeq2/limma full-results CSV (Gene, log2FoldChange, padj).

Outputs (PNG, 300 dpi) under data/<cell>_data/volcano_<cell>.png
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

try:
    from adjustText import adjust_text
    _HAVE_ADJUST = True
except Exception:
    _HAVE_ADJUST = False

REPO = Path("/projects/mending/Raul/GlomerulusNetwork")
DATA = REPO / "data"

LFC_CUT = 1.5      # |log2FC| threshold  (thesis DEG cutoff)
PADJ_CUT = 0.05    # adjusted-p threshold
N_LABEL = 10       # label this many top DE genes per panel

COLORS = {
    "NO":        "#bdbdbd",
    "UP":        "#f2a8a8",
    "UP & DE":   "#d62728",
    "DOWN":      "#a9a9de",
    "DOWN & DE": "#1f3b9b",
}
ORDER = ["NO", "DOWN", "UP", "DOWN & DE", "UP & DE"]  # draw NO first, DE on top

CELLS = {
    "pec": {
        "title": "PEC",
        "ncols": 2,
        "panels": [
            ("EGFR-OE vs Control", "pec_data/deseq2_results/PARCC_DESeq2_PEC_EGFR_OE_results_full_results_human.csv"),
            ("TGFB1-OE vs Control", "pec_data/deseq2_results/PARCC_DESeq2_PEC_TGFB1_OE_results_full_results_human.csv"),
        ],
    },
    "glomerulus": {
        "title": "Glomerulus",
        "ncols": 2,
        "panels": [
            ("FSGS vs Control (human)", "glomerulus_data/deseq2_results/HumanGlom_FSGS_DESeq2_full_results.csv"),
            ("VASN-KO vs WT (mouse)", "glomerulus_data/deseq2_results/MouseGlom_VASN_KO_DESeq2_full_results.csv"),
        ],
    },
    "podocyte": {
        "title": "Podocyte",
        "ncols": 2,
        # Thesis-matching regeneration (export_pod_deseq2_thesis.R): LATS2/RARRES1/
        # GPR124 reproduce the thesis exactly; VASN_KD's RSEM length-offset path is
        # DESeq2-version-sensitive (host 1.32 = 11/124 vs thesis 14/71).
        "panels": [
            ("VASN-KD vs Control", "podocyte_data/deseq2_results_thesis/VASN_KD_DESeq2_full_results.csv"),
            ("LATS2-OE vs Control", "podocyte_data/deseq2_results_thesis/LATS2_OE_DESeq2_full_results.csv"),
            ("RARRES1-OE vs Control", "podocyte_data/deseq2_results_thesis/RARRES1_OE_DESeq2_full_results.csv"),
            ("GPR124-OE vs Control", "podocyte_data/deseq2_results_thesis/GPR124_OE_DESeq2_full_results.csv"),
        ],
    },
}


def classify(lfc, padj):
    cat = np.full(len(lfc), "NO", dtype=object)
    sig = padj < PADJ_CUT
    up = lfc > LFC_CUT
    dn = lfc < -LFC_CUT
    cat[up] = "UP"
    cat[dn] = "DOWN"
    cat[up & sig] = "UP & DE"
    cat[dn & sig] = "DOWN & DE"
    return cat


def draw_panel(ax, csv, title):
    df = pd.read_csv(DATA / csv)
    gene = df.columns[0] if "Gene" not in df.columns else "Gene"
    lfc = pd.to_numeric(df["log2FoldChange"], errors="coerce")
    padj = pd.to_numeric(df["padj"], errors="coerce")
    keep = lfc.notna() & padj.notna()
    df, lfc, padj = df[keep].copy(), lfc[keep], padj[keep]
    padj = padj.clip(lower=1e-300)
    nlp = -np.log10(padj)
    cat = classify(lfc.values, padj.values)

    for c in ORDER:
        m = cat == c
        if m.any():
            ax.scatter(lfc[m], nlp[m], s=10, c=COLORS[c], edgecolors="none",
                       alpha=0.7 if c == "NO" else 0.9, rasterized=True)

    ax.axhline(-np.log10(PADJ_CUT), ls=":", c="grey", lw=0.8)
    ax.axvline(LFC_CUT, ls=":", c="grey", lw=0.8)
    ax.axvline(-LFC_CUT, ls=":", c="grey", lw=0.8)

    # label top-N DE genes by significance
    is_de = np.isin(cat, ["UP & DE", "DOWN & DE"])
    de = df[is_de].assign(_nlp=nlp[is_de].values)
    top = de.nlargest(N_LABEL, "_nlp")
    texts = []
    for _, r in top.iterrows():
        x = float(r["log2FoldChange"]); y = float(r["_nlp"])
        t = ax.text(x, y, str(r[gene]), fontsize=7,
                    bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="0.5", lw=0.5))
        texts.append(t)
    if _HAVE_ADJUST and texts:
        adjust_text(texts, ax=ax,
                    arrowprops=dict(arrowstyle="-", color="0.5", lw=0.4))

    n_de = int(is_de.sum())
    ax.set_title(f"{title}\n{n_de} DEGs", fontsize=9, fontweight="bold")
    ax.set_xlabel(r"log$_2$(fold-change)", fontsize=8)
    ax.set_ylabel(r"$-\log_{10}$(p$_{adj}$)", fontsize=8)
    ax.tick_params(labelsize=7)


def draw_cell(cell_key):
    cfg = CELLS[cell_key]
    panels = cfg["panels"]
    ncols = cfg["ncols"]
    nrows = int(np.ceil(len(panels) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(4.4 * ncols, 4.0 * nrows),
                             squeeze=False)
    axes = axes.ravel()
    for ax, (title, csv) in zip(axes, panels):
        if (DATA / csv).exists():
            draw_panel(ax, csv, title)
        else:
            ax.text(0.5, 0.5, f"missing:\n{csv}", ha="center", va="center",
                    fontsize=7, transform=ax.transAxes)
            ax.set_axis_off()
    for ax in axes[len(panels):]:
        ax.set_axis_off()

    handles = [plt.Line2D([0], [0], marker="o", ls="", mfc=COLORS[c], mec="none",
                          ms=7, label=c) for c in ["DOWN", "DOWN & DE", "NO", "UP", "UP & DE"]]
    fig.legend(handles=handles, loc="lower center", ncol=5, frameon=False,
               fontsize=8, bbox_to_anchor=(0.5, -0.02), title="DEGs")
    fig.suptitle(f"{cfg['title']} — DESeq2 differential expression "
                 f"(|log$_2$FC| > {LFC_CUT}, p$_{{adj}}$ < {PADJ_CUT})",
                 fontsize=11, fontweight="bold")
    fig.tight_layout(rect=(0, 0.05, 1, 0.96))
    out = DATA / f"{cell_key}_data" / f"volcano_{cell_key}.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {out}")


if __name__ == "__main__":
    import sys
    keys = sys.argv[1:] or ["pec", "glomerulus", "podocyte"]
    for k in keys:
        draw_cell(k)
