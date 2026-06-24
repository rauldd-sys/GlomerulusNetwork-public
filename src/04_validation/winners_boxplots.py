#!/usr/bin/env python3
"""Tukey box plots of lenient & driven pass across the validated model set, per cell,
each model at its highest-solvable zeta. Two groupings:
  fig_box_byPKN_<cell>.png      : one box per PKN (distribution over its binmodes)
  fig_box_bybinmode_<cell>.png  : one box per binmode (distribution over PKNs)
Top lenient (gold star) and top driven (red star) winners marked on the matching panel.
Kruskal-Wallis H-test p in each title (do groups differ at all?).
"""
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import kruskal
GN="/projects/mending/Raul/GlomerulusNetwork"; OUT=f"{GN}/figures"
VS={"POD":"/projects/mending/Raul/Sweep_Podocyte/signfix_matrix/VALIDATION_SUMMARY_pod.tsv",
    "PEC":"/projects/mending/Raul/Sweep_PEC/signfix_matrix/VALIDATION_SUMMARY_pec.tsv"}
ds=pd.read_csv(f"{GN}/models/promising_cross_exp/DRIVEN_SCORE.tsv",sep="\t")
BINS=["raw","combatseq","uq","uqcombat","uqlog"]

def data(cell):
    v=pd.read_csv(VS[cell],sep="\t")
    v=v[(v.variant=="connected")&(v.fold=="folded")&(v.engine=="maboss")].copy()
    v["lenient"]=v.Lenient/v.Scorable
    d=ds[ds.cell==cell][["pkn","binmode","yield_"]].rename(columns={"yield_":"driven"})
    m=v.merge(d,on=["pkn","binmode"],how="inner")
    return m

def kw(groups):
    g=[x.values for x in groups if len(x)>0]
    try: return kruskal(*g).pvalue if len(g)>1 else np.nan
    except Exception: return np.nan

def boxpanel(ax,m,by,metric,order,winner,color,title):
    groups=[m[m[by]==k][metric].dropna() for k in order]
    ax.boxplot(groups,labels=order,showmeans=True,
               medianprops=dict(color="black"),meanprops=dict(marker="d",mfc="white",mec="black",ms=5))
    rng=np.random.RandomState(1)
    for i,g in enumerate(groups):
        ax.scatter(np.full(len(g),i+1)+(rng.rand(len(g))-0.5)*0.18,g,s=14,c=color,alpha=0.5,
                   edgecolors="k",linewidths=0.2,zorder=3)
    if winner is not None:
        wk,wv=winner
        if wk in order:
            ax.scatter([order.index(wk)+1],[wv],marker="*",s=520,c=color,edgecolors="k",
                       linewidths=1.1,zorder=6)
    p=kw(groups)
    ax.set_ylabel(metric+" / scorable")
    ax.set_title(f"{title}   (Kruskal-Wallis p={p:.2g})",fontsize=9)
    ax.tick_params(axis="x",labelrotation=90,labelsize=6.5)
    ax.axhline(m[metric].median(),color="grey",ls="--",lw=0.7)

for cell in ["POD","PEC"]:
    m=data(cell)
    tl=m.sort_values("lenient",ascending=False).iloc[0]
    td=m.sort_values("driven",ascending=False).iloc[0]
    pkn_order=sorted(m.pkn.unique())

    # ---- by PKN ----
    fig,axs=plt.subplots(2,1,figsize=(13,9))
    boxpanel(axs[0],m,"pkn","lenient",pkn_order,(tl.pkn,tl.lenient),"gold",
             f"{cell} — LENIENT pass by PKN (box over binmodes); ★=top model")
    boxpanel(axs[1],m,"pkn","driven",pkn_order,(td.pkn,td.driven),"red",
             f"{cell} — DRIVEN pass by PKN (box over binmodes); ★=top model")
    fig.suptitle(f"{cell}: pass-rate distribution across PKNs (each model at highest-solvable ζ)",fontsize=12)
    fig.tight_layout(); fig.savefig(f"{OUT}/fig_box_byPKN_{cell}.png",dpi=200); plt.close(fig)
    print(f"wrote fig_box_byPKN_{cell}.png")

    # ---- by binmode ----
    fig,axs=plt.subplots(1,2,figsize=(13,5.2))
    boxpanel(axs[0],m,"binmode","lenient",BINS,(tl.binmode,tl.lenient),"gold",
             f"{cell} — LENIENT by binmode (box over PKNs); ★=top model")
    boxpanel(axs[1],m,"binmode","driven",BINS,(td.binmode,td.driven),"red",
             f"{cell} — DRIVEN by binmode (box over PKNs); ★=top model")
    for a in axs: a.tick_params(axis="x",labelrotation=0,labelsize=9)
    fig.suptitle(f"{cell}: pass-rate distribution across binarization methods (each model at highest-solvable ζ)",fontsize=12)
    fig.tight_layout(); fig.savefig(f"{OUT}/fig_box_bybinmode_{cell}.png",dpi=200); plt.close(fig)
    print(f"wrote fig_box_bybinmode_{cell}.png")
