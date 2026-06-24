#!/usr/bin/env python3
"""Figure for the driven-connectivity validation score.
 A: distribution of driven-passes per model, per cell (POD has a tail to 5; PEC caps at 1).
 B: driven-yield vs lenient pass rate per model — the lenient leaders are not the driven leaders.
"""
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
GN="/projects/mending/Raul/GlomerulusNetwork"; OUT=f"{GN}/models/promising_cross_exp/pca_comparison"
ds=pd.read_csv(f"{GN}/models/promising_cross_exp/DRIVEN_SCORE.tsv",sep="\t")
# lenient per selected model from the longtable
lt={}
for cell,root in [("POD","Sweep_Podocyte"),("PEC","Sweep_PEC")]:
    d=pd.read_csv(f"/projects/mending/Raul/{root}/signfix_matrix/longtable_{cell.lower()}.csv")
    g=d.groupby(["pkn","binmode","zeta"]).agg(lenient=("passed","sum"),scor_lt=("passed","size")).reset_index()
    g["cell"]=cell; lt[cell]=g
LT=pd.concat(lt.values())
ds=ds.merge(LT,on=["cell","pkn","binmode","zeta"],how="left")
ds["lenient_rate"]=ds.lenient/ds.scor_lt
COL={"POD":"#2c7fb8","PEC":"#d95f02"}
fig,ax=plt.subplots(1,2,figsize=(12,4.8))
# A: driven-pass distribution
mx=int(ds.driven_pass.max()); bins=np.arange(-0.5,mx+1.5)
for cell in ["POD","PEC"]:
    v=ds[ds.cell==cell].driven_pass
    ax[0].hist(v,bins=bins,alpha=0.6,color=COL[cell],label=f"{cell} (n={len(v)})",edgecolor="k",lw=0.4)
ax[0].set_xticks(range(mx+1)); ax[0].set_xlabel("driven passes per model (directed pert→readout AND passes)")
ax[0].set_ylabel("number of models"); ax[0].set_title("A  Driven-pass distribution"); ax[0].legend(frameon=False)
# B: driven yield vs lenient rate
for cell in ["POD","PEC"]:
    d=ds[ds.cell==cell].dropna(subset=["lenient_rate"])
    ax[1].scatter(d.lenient_rate,d.yield_,c=COL[cell],s=40,edgecolor="k",lw=0.3,alpha=0.8,label=cell)
ax[1].set_xlabel("lenient pass rate"); ax[1].set_ylabel("driven yield (driven_pass / scorable)")
ax[1].set_title("B  Lenient leaders are not driven leaders"); ax[1].legend(frameon=False)
from scipy.stats import spearmanr
r,p=spearmanr(ds.lenient_rate.fillna(0),ds.yield_)
ax[1].text(0.02,0.95,f"Spearman r={r:+.2f}",transform=ax[1].transAxes,fontsize=9,va="top")
fig.suptitle("Structural-causal validation score across all selected models",fontsize=12)
fig.tight_layout(rect=[0,0,1,0.95]); fig.savefig(f"{OUT}/fig_driven_score.png",dpi=200); plt.close(fig)
print("wrote fig_driven_score.png")
print(f"Spearman(lenient_rate, driven_yield) = {r:+.3f} (p={p:.3g})")
