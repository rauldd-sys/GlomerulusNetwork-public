#!/usr/bin/env python3
"""Full-matrix connected/MaBoSS validation heatmaps, per cell type.

Unlike fig_solvability_lenient_* / fig_driven_yield_* (which collapse to 5 curated
pipelines), this maps ALL solved models on the real signfix grid:
    rows  = PKN (20)             cols = binmode (5)
    cell value (left panel)  = Lenient / Scorable   (perturbation-independent pass)
    cell value (right panel) = driven_pass / Scorable (perturbation-driven pass)
Each cell is annotated "passes/scorable" + the selected zeta. Grey = did not solve
(or not scorable). All numbers are connected-component, constant-folded, MaBoSS engine.

Sources:
    Lenient: Sweep_{Podocyte,PEC}/signfix_matrix/VALIDATION_SUMMARY_{pod,pec}.tsv
             (variant=connected, fold=folded, engine=maboss)
    Driven : models/promising_cross_exp/DRIVEN_SCORE.tsv (yield_ = driven_pass/scorable)

Run:  python src/04_validation/full_matrix_validation_heatmap.py
"""
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib import cm

GN  = "/projects/mending/Raul/GlomerulusNetwork"
OUT = f"{GN}/figures"
VS  = {"POD": "/projects/mending/Raul/Sweep_Podocyte/signfix_matrix/VALIDATION_SUMMARY_pod.tsv",
       "PEC": "/projects/mending/Raul/Sweep_PEC/signfix_matrix/VALIDATION_SUMMARY_pec.tsv"}
DRIVEN = f"{GN}/models/promising_cross_exp/DRIVEN_SCORE.tsv"
BINORDER = ["raw", "combatseq", "uq", "uqcombat", "uqlog"]

ds = pd.read_csv(DRIVEN, sep="\t")

def grid(df, value_col, scor_col, pkns):
    """Return (M=value matrix, A=annotation matrix) over pkns x BINORDER."""
    M = np.full((len(pkns), len(BINORDER)), np.nan)
    A = [["" for _ in BINORDER] for _ in pkns]
    for i, pk in enumerate(pkns):
        for j, bm in enumerate(BINORDER):
            r = df[(df.pkn == pk) & (df.binmode == bm)]
            if not len(r):
                continue
            ro = r.iloc[0]
            sc = ro[scor_col]
            if sc and sc > 0:
                M[i, j] = ro[value_col] / sc
                A[i][j] = f"{int(ro[value_col])}/{int(sc)}\nζ{ro.zeta:g}"
    return M, A

def panel(ax, M, A, pkns, cmap_name, vmax, title, cbar_label):
    cmap = cm.get_cmap(cmap_name).copy(); cmap.set_bad("#e8e8e8")
    im = ax.imshow(M, aspect="auto", cmap=cmap, vmin=0, vmax=vmax)
    ax.set_xticks(range(len(BINORDER))); ax.set_xticklabels(BINORDER, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(len(pkns))); ax.set_yticklabels(pkns, fontsize=7)
    thr = vmax * 0.55
    for i in range(len(pkns)):
        for j in range(len(BINORDER)):
            if not np.isnan(M[i, j]):
                ax.text(j, i, A[i][j], ha="center", va="center", fontsize=5.0,
                        color="w" if M[i, j] < thr else "k")
    ax.set_xlabel("binarisation mode"); ax.set_title(title, fontsize=10)
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label=cbar_label)

for cell in ["POD", "PEC"]:
    df = pd.read_csv(VS[cell], sep="\t")
    cm_ = df[(df.variant == "connected") & (df.fold == "folded") & (df.engine == "maboss")].copy()
    dsc = ds[ds.cell == cell].copy()
    pkns = sorted(set(cm_.pkn) | set(dsc.pkn))     # union, alpha-grouped by family
    Ml, Al = grid(cm_,  "Lenient",     "Scorable", pkns)
    Md, Ad = grid(dsc,  "driven_pass", "scorable", pkns)

    fig, (axL, axR) = plt.subplots(1, 2, figsize=(15, 10), constrained_layout=True)
    panel(axL, Ml, Al, pkns, "viridis", 0.6,
          f"{cell} — lenient / scorable", "lenient / scorable")
    panel(axR, Md, Ad, pkns, "magma",   0.2,
          f"{cell} — driven-pass / scorable", "driven_pass / scorable")
    fig.suptitle(f"{cell} — full signfix matrix (PKN × binmode), connected-component / "
                 f"constant-folded / MaBoSS  (grey = did not solve)", fontsize=12)
    out = f"{OUT}/fig_fullmatrix_validation_{cell}.png"
    fig.savefig(out, dpi=200); plt.close(fig)
    nL = int(np.isfinite(Ml).sum()); nD = int(np.isfinite(Md).sum())
    print(f"wrote {out}  (lenient cells={nL}, driven cells={nD})")
