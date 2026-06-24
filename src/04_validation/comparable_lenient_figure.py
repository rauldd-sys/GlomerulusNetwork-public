#!/usr/bin/env python3
"""Per-group PASS/FAIL matrix on the SHARED scorable experiments (top-3 comparison).
Rows = the 3 models (ordered by lenient-on-shared), cols = shared experiments.
green=PASS, red=FAIL. Row label shows lenient_shared = passes/|shared|.
"""
import pandas as pd, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
GN="/projects/mending/Raul/GlomerulusNetwork"; OUT=f"{GN}/figures"
VS={"POD":"/projects/mending/Raul/Sweep_Podocyte/signfix_matrix/VALIDATION_SUMMARY_pod.tsv",
    "PEC":"/projects/mending/Raul/Sweep_PEC/signfix_matrix/VALIDATION_SUMMARY_pec.tsv"}
SEL={"POD":"/projects/mending/Raul/Sweep_Podocyte/signfix_matrix/SELECTED_pod.tsv",
     "PEC":"/projects/mending/Raul/Sweep_PEC/signfix_matrix/SELECTED_pec.tsv"}
ds=pd.read_csv(f"{GN}/models/promising_cross_exp/DRIVEN_SCORE.tsv",sep="\t")

def sel_dir(cell):
    return pd.read_csv(SEL[cell],sep="\t")[["pkn","binmode","model_dir"]]
def lenient_tbl(cell):
    v=pd.read_csv(VS[cell],sep="\t"); v=v[(v.variant=="connected")&(v.fold=="folded")&(v.engine=="maboss")].copy()
    v["lenient_frac"]=v.Lenient/v.Scorable; return v.merge(sel_dir(cell),on=["pkn","binmode"],how="left")
def driven_tbl(cell):
    return ds[ds.cell==cell].merge(sel_dir(cell),on=["pkn","binmode"],how="left")
def smap(md):
    t=pd.read_csv(f"{md}/validation/connected/folded/res_maboss.tsv",sep="\t")
    t=t[t.Status.isin(["PASS","FAIL"])]
    return {str(r.Perturbation):(r.Status=="PASS") for _,r in t.iterrows()}

groups=[]
pl=lenient_tbl("PEC").sort_values(["lenient_frac","Lenient"],ascending=False).head(3); groups.append(("PEC — top 3 by lenient",pl))
ql=lenient_tbl("POD").sort_values(["lenient_frac","Lenient"],ascending=False).head(3); groups.append(("POD — top 3 by lenient",ql))
qd=driven_tbl("POD").sort_values(["yield_","driven_pass"],ascending=False).head(3); groups.append(("POD — top 3 by DRIVEN (scored on lenient)",qd))

cmap=ListedColormap(["#d6604d","#4daf4a"])  # 0=FAIL red, 1=PASS green
fig,axs=plt.subplots(3,1,figsize=(13,9))
for ax,(label,g) in zip(axs,groups):
    maps=[smap(r.model_dir) for _,r in g.iterrows()]
    shared=sorted(set.intersection(*[set(m) for m in maps]))
    names=[f"{r.pkn}/{r.binmode}/z{r.zeta:g}" for _,r in g.iterrows()]
    sh=[sum(m[e] for e in shared)/len(shared) for m in maps]
    order=np.argsort(sh)[::-1]
    M=np.array([[1 if maps[i][e] else 0 for e in shared] for i in order])
    rlab=[f"{names[i]}   [{sum(maps[i][e] for e in shared)}/{len(shared)}={sh[i]:.2f}]" for i in order]
    ax.imshow(M,aspect="auto",cmap=cmap,vmin=0,vmax=1)
    ax.set_xticks(range(len(shared))); ax.set_xticklabels(shared,rotation=90,fontsize=7)
    ax.set_yticks(range(len(rlab))); ax.set_yticklabels(rlab,fontsize=8)
    # star the top row (winner)
    ax.text(-0.6,0,"★",fontsize=15,color="goldenrod",va="center",ha="right")
    ax.set_title(f"{label}  —  {len(shared)} shared scorable experiments  (green=PASS, red=FAIL)",fontsize=9)
fig.suptitle("Top-3 models compared on their COMMON experiment set (fair lenient comparison)",fontsize=12)
fig.tight_layout(); fig.savefig(f"{OUT}/fig_comparable_lenient_top3.png",dpi=200); plt.close(fig)
print("wrote fig_comparable_lenient_top3.png")
