#!/usr/bin/env python
"""Manuscript figure: GO/pathway over-representation per connected cluster.

One figure per cell type.  Grouped horizontal dot plot:
  * rows  = representative enriched terms, grouped by connected cluster (module),
  * x     = significance, -log10(FDR),
  * size  = number of module genes in the term (intersection),
  * color = cluster identity (alternating shaded bands), hub genes annotated.

Per cluster we keep 1 best ontology (GO) term + 1 best pathway (KEGG/Reactome)
term, redundancy-filtered on term-name tokens, so labels stay specific.
Reads the enrichment_per_cluster.json produced by go_enrichment_clusters.py.
"""
import os
import json
import textwrap
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

RUNS = [
    ("Podocyte", "Podocyte — ComBat-seq, FDR 0.05 (bin 0.02)",
     "models/promising_runs/Podocyte_combatseq_FDR005_bin0.02", "figures/go_enrichment_podocyte"),
    ("PEC", "Parietal epithelial cells — raw per-exp, FDR 0.05",
     "models/promising_runs/PEC_raw_FDR005", "figures/go_enrichment_pec"),
]
GO_SRC = {"GO:BP"}                # Biological Process = most interpretable ontology
PATH_SRC = {"KEGG", "REAC"}
N_PER_CLUSTER = 2
PALETTE = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd', '#8c564b',
           '#e377c2', '#17becf', '#bcbd22', '#393b79', '#637939', '#843c39']
STOP = {'of', 'the', 'to', 'via', 'by', 'and', 'or', 'a', 'an', 'in',
        'process', 'regulation', 'positive', 'negative', 'pathway'}


def toks(name):
    return {w for w in name.lower().replace(',', ' ').replace('-', ' ').split() if w not in STOP}


def redundant(name, chosen):
    t = toks(name)
    for c in chosen:
        tc = toks(c)
        if t and tc and len(t & tc) / len(t | tc) >= 0.5:
            return True
    return False


def pick_terms(rows):
    """1 ontology + 1 pathway term, redundancy-filtered; fallback to 2 ontology."""
    rows = sorted(rows, key=lambda r: r["FDR"])
    go = [r for r in rows if r["source"] in GO_SRC]
    pa = [r for r in rows if r["source"] in PATH_SRC]
    chosen, names = [], []
    if go:
        chosen.append(go[0]); names.append(go[0]["term_name"])
    for r in pa:
        if not redundant(r["term_name"], names):
            chosen.append(r); names.append(r["term_name"]); break
    # fill remaining slots with next non-redundant ontology terms
    for r in go[1:]:
        if len(chosen) >= N_PER_CLUSTER:
            break
        if not redundant(r["term_name"], names):
            chosen.append(r); names.append(r["term_name"])
    return chosen[:N_PER_CLUSTER]


def make_figure(short, title, run, outbase):
    rows = json.load(open(os.path.join(run, "go_enrichment", "enrichment_per_cluster.json")))
    by = {}
    for r in rows:
        by.setdefault(r["cluster"], []).append(r)
    clusters = sorted(by, key=lambda c: min(x["FDR"] for x in by[c]))  # most significant module first

    # assemble plotting rows (top of plot = first cluster)
    plot = []                       # (term_label, fdr, count, cluster_idx, cid, hubs)
    bands = []                      # (y0, y1, cluster_idx, cid, hubs)
    y = 0
    for ci, cid in enumerate(clusters):
        sel = pick_terms(by[cid])
        if not sel:
            continue
        hubs = sel[0]["hub_genes"].split(",")[:3]
        y0 = y
        for r in sel:
            label = "\n".join(textwrap.wrap(r["term_name"], 42)[:2])
            plot.append((label, r["FDR"], r["intersection_size"], ci, cid, hubs))
            y += 1
        bands.append((y0, y, ci, cid, hubs))

    n = len(plot)
    fig, ax = plt.subplots(figsize=(10.0, max(5.5, 0.46 * n + 1.6)))
    yloc = np.arange(n)[::-1]       # row 0 at top

    # alternating cluster bands + cluster/hub labels on the right margin
    for (y0, y1, ci, cid, hubs) in bands:
        yy = yloc[y0:y1]
        color = PALETTE[ci % len(PALETTE)]
        ax.axhspan(yy.min() - 0.5, yy.max() + 0.5,
                   color=color, alpha=0.08, zorder=0)
        ax.text(1.015, (yy.min() + yy.max()) / 2, f"{cid}: {', '.join(hubs)}",
                transform=ax.get_yaxis_transform(), va="center", ha="left",
                fontsize=7.2, color=color, fontweight="bold")

    xs = [-np.log10(p) for (_, p, _, _, _, _) in plot]
    counts = np.array([c for (_, _, c, _, _, _) in plot])
    colors = [PALETTE[ci % len(PALETTE)] for (_, _, _, ci, _, _) in plot]
    sizes = 30 + 36 * np.sqrt(counts)

    # stems (lollipop) then dots
    for xi, yi, col in zip(xs, yloc, colors):
        ax.plot([0, xi], [yi, yi], color=col, lw=1.0, alpha=0.45, zorder=1)
    ax.scatter(xs, yloc, s=sizes, c=colors, edgecolor="white", linewidth=0.7,
               zorder=3)

    ax.set_yticks(yloc)
    ax.set_yticklabels([p[0] for p in plot], fontsize=8.5)
    ax.set_ylim(-0.7, n - 0.3)
    ax.set_xlabel(r"enrichment significance  $-\log_{10}(\mathrm{FDR})$", fontsize=10)
    ax.set_xlim(0, max(xs) * 1.12)

    # FDR reference lines
    for thr, ls, lab in [(0.05, "--", "FDR 0.05"), (0.20, ":", "FDR 0.20")]:
        x = -np.log10(thr)
        ax.axvline(x, color="grey", ls=ls, lw=1.0, zorder=2)
        ax.text(x, n - 0.4, lab, rotation=90, va="top", ha="right",
                fontsize=7, color="grey")

    ax.set_title(title, fontsize=12, fontweight="bold", loc="left", pad=10)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis="y", length=0)

    # gene-count size legend
    leg_counts = [5, 25, 100]
    handles = [Line2D([0], [0], marker="o", color="w", markerfacecolor="grey",
                      markeredgecolor="white",
                      markersize=np.sqrt(30 + 36 * np.sqrt(c)) / 1.6,
                      label=f"{c} genes") for c in leg_counts]
    ax.legend(handles=handles, title="module genes\nin term", loc="lower right",
              frameon=False, labelspacing=1.2, borderpad=1.0,
              fontsize=8, title_fontsize=8)

    fig.text(0.005, 0.005,
             "ORA (g:Profiler g:GOSt) · clusters = connected components ≥10 genes · "
             "background = GENESET universe · BH-FDR",
             fontsize=6.5, color="grey")
    fig.subplots_adjust(left=0.38, right=0.80, top=0.93, bottom=0.10)

    os.makedirs(os.path.dirname(outbase), exist_ok=True)
    fig.savefig(outbase + ".pdf")
    fig.savefig(outbase + ".png", dpi=300)
    plt.close(fig)
    print(f"{short}: {n} term-rows / {len(bands)} clusters -> {outbase}.pdf/.png")


if __name__ == "__main__":
    os.chdir(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    for short, title, run, out in RUNS:
        make_figure(short, title, run, out)
