#!/usr/bin/env python3
"""Does a binarisation's DESeq2-direction recovery predict its validation lenient/scorable rate?
x = directional DESeq2 recall of the binarisation (binmode x zeta), from confusion_pipelines.csv
y = lenient/scorable validation rate (combo x zeta), from ALLZETA_VALIDATION.tsv
One point per validated (combo, zeta); recall is shared by combos with the same binmode.
"""
import os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
GN="/projects/mending/Raul/GlomerulusNetwork"
OUT=f"{GN}/models/promising_cross_exp/pca_comparison"
val=pd.read_csv(f"{GN}/models/promising_cross_exp/ALLZETA_VALIDATION.tsv",sep="\t")
val=val[val.Lenient.notna()].copy()
val["rate"]=val.Lenient.astype(int)/val.Scorable.astype(int)
conf={"POD":pd.read_csv(f"{GN}/data/podocyte_data/binarization_validation/confusion_pipelines.csv"),
      "PEC":pd.read_csv(f"{GN}/data/pec_data/binarization_validation/confusion_pipelines.csv")}
for c in conf.values(): c["recall"]=(c.recall_up+c.recall_down)/2
BMC={"raw":"#1b9e77","combatseq":"#d95f02","uq":"#7570b3"}
fig,axes=plt.subplots(1,2,figsize=(13,5.2)); rows=[]
for ax,cell in zip(axes,["POD","PEC"]):
    v=val[val.cell==cell].copy(); cf=conf[cell][["zeta","pipeline","recall"]].rename(columns={"pipeline":"binmode"})
    m=v.merge(cf,on=["binmode","zeta"],how="left").dropna(subset=["recall"])
    for bm,g in m.groupby("binmode"):
        ax.scatter(g.recall,g.rate,c=BMC.get(bm,"#999"),s=55,edgecolor="k",lw=.4,label=bm,alpha=.85)
    r,p=spearmanr(m.recall,m.rate)
    rows.append((cell,len(m),r,p))
    # OLS trend
    if len(m)>2:
        b=np.polyfit(m.recall,m.rate,1); xs=np.linspace(m.recall.min(),m.recall.max(),20)
        ax.plot(xs,np.polyval(b,xs),"k--",lw=1,alpha=.6)
    ax.set_xlabel("DESeq2 directional recall of the binarisation (binmode × ζ)")
    ax.set_ylabel("validation lenient / scorable")
    ax.set_title(f"{cell}: Spearman r={r:+.2f}, p={p:.2g} (n={len(m)})")
    ax.legend(frameon=False,fontsize=8,title="binarisation")
fig.suptitle("Does binarisation DESeq2-fidelity predict validation? (each point = a validated combo × ζ)",fontsize=12)
fig.tight_layout(rect=[0,0,1,0.95]); fig.savefig(f"{OUT}/fig_recall_vs_lenient.png",dpi=200); plt.close(fig)
print("wrote fig_recall_vs_lenient.png")
for cell,n,r,p in rows: print(f"  {cell}: Spearman(recall, lenient-rate) r={r:+.3f} p={p:.3g} (n={n})")
PY=0
