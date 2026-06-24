#!/usr/bin/env python
"""One Tukey boxplot per variable, the 8 candidate models on the x-axis (4 POD | 4 PEC), each box the
distribution over that model's 100 BONESIS solutions. Reads SOLBOX_TOPOLOGY.tsv and, when present,
SOLBOX_VALIDATION.tsv. Individual figures per variable + a combined panel per group."""
import os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

GN = "/projects/mending/Raul/GlomerulusNetwork"
OUT = f"{GN}/models/promising_cross_exp/pca_comparison"
ORDER = ["POD_driven_anywhere", "POD_carried", "POD_V_path", "POD_lenient",
         "PEC_V_driven", "PEC_carried", "PEC_lenient", "PEC_standout"]
DISP = {"POD_driven_anywhere": "driven\n(anywhere)", "POD_carried": "carried\n(rep)",
        "POD_V_path": "V\n(path)", "POD_lenient": "lenient",
        "PEC_V_driven": "V\n(driven)", "PEC_carried": "carried", "PEC_lenient": "lenient",
        "PEC_standout": "standout"}
CELLC = {"POD": "#2c7fb8", "PEC": "#d95f0e"}
TOPO = [("nodes", "nodes"), ("edges", "edges"), ("components", "weakly-connected components"),
        ("giant", "giant component (nodes)"), ("inhibition", "inhibitory edges (%)")]
VALV = [("scorable", "scorable experiments"), ("lenient", "lenient passes"),
        ("strict", "strict passes"), ("nil", "all-off-expected passes"),
        ("directed_path", "directed-path (testable) experiments"),
        ("driven_pass", "driven passes"), ("gene_pct", "gene accuracy (%)")]


def load():
    t = pd.read_csv(f"{GN}/models/promising_cross_exp/SOLBOX_TOPOLOGY.tsv", sep="\t")
    vp = f"{GN}/models/promising_cross_exp/SOLBOX_VALIDATION.tsv"
    if os.path.exists(vp) and os.path.getsize(vp) > 10:
        v = pd.read_csv(vp, sep="\t")
        if len(v):
            t = t.merge(v.drop(columns=[c for c in ["cell", "axis", "nodes", "edges", "components", "giant", "inhibition"] if c in v], errors="ignore"),
                        on=["label", "sol_idx"], how="left", suffixes=("", "_v"))
    return t


def one_ax(ax, d, col, ylab):
    present = [m for m in ORDER if m in set(d.label) and d[d.label == m][col].notna().any()]
    data = [d[d.label == m][col].dropna().values for m in present]
    pos = list(range(1, len(present) + 1))
    bp = ax.boxplot(data, positions=pos, widths=0.6, whis=1.5, patch_artist=True,
                    medianprops=dict(color="black"), flierprops=dict(marker="", alpha=0))
    for patch, m in zip(bp["boxes"], present):
        patch.set_facecolor(CELLC[m.split("_")[0]]); patch.set_alpha(0.35)
    for i, (m, vals) in enumerate(zip(present, data), 1):
        ax.scatter(np.random.normal(i, 0.05, len(vals)), vals, s=9, alpha=0.45,
                   color=CELLC[m.split("_")[0]], edgecolors="none")
    npod = sum(1 for m in present if m.startswith("POD"))
    if 0 < npod < len(present):
        ax.axvline(npod + 0.5, color="grey", ls="--", lw=0.8)
    ax.set_xticks(pos); ax.set_xticklabels([DISP[m] for m in present], fontsize=7)
    ax.set_ylabel(ylab, fontsize=9); ax.tick_params(axis="y", labelsize=8)
    ax.margins(x=0.02)


def main():
    d = load()
    have = set(d.columns)
    groups = [("topology", TOPO)] + ([("validation", [v for v in VALV if v[0] in have])]
                                     if any(v[0] in have for v in VALV) else [])
    for gname, vlist in groups:
        # individual figures
        for col, ylab in vlist:
            if col not in have:
                continue
            fig, ax = plt.subplots(figsize=(7.2, 4.0))
            one_ax(ax, d, col, ylab)
            ax.set_title(ylab[0].upper() + ylab[1:], fontsize=10)
            fig.text(0.5, 0.005, "POD (blue, 4 models)   |   PEC (orange, 4 models)   each box = 100 solutions",
                     ha="center", fontsize=7, color="#555")
            fig.tight_layout(rect=[0, 0.03, 1, 1])
            fig.savefig(f"{OUT}/fig_solbox_{col}.png", dpi=200); plt.close(fig)
        # combined panel
        cols = [c for c in vlist if c[0] in have]
        n = len(cols); ncol = 3; nrow = int(np.ceil(n / ncol))
        fig, axes = plt.subplots(nrow, ncol, figsize=(4.6 * ncol, 3.5 * nrow))
        axes = np.array(axes).reshape(-1)
        for ax, (col, ylab) in zip(axes, cols):
            one_ax(ax, d, col, ylab); ax.set_title(ylab[0].upper() + ylab[1:], fontsize=9)
        for ax in axes[n:]:
            ax.axis("off")
        fig.suptitle(f"100-solution {gname} per candidate model (POD blue | PEC orange)", fontsize=12)
        fig.tight_layout(rect=[0, 0, 1, 0.97])
        fig.savefig(f"{OUT}/fig_solbox_{gname}_panel.png", dpi=200); plt.close(fig)
        print(f"wrote {n} fig_solbox_*.png + fig_solbox_{gname}_panel.png")


if __name__ == "__main__":
    main()
