#!/usr/bin/env python3
"""(1) Is the driven score collinear with the binarisation threshold zeta?
   (2) Heatmap: driven_pass/scorable (yield) per podocyte pipeline at each zeta; grey = did not solve.
Uses DRIVEN_CONNECTIVITY.tsv (4 pipelines + raw-bin x UQ-perexp, all solved zeta, both cells)."""
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib import cm
from scipy.stats import spearmanr
GN="/projects/mending/Raul/GlomerulusNetwork"; OUT=f"{GN}/models/promising_cross_exp/pca_comparison"
d=pd.read_csv(f"{GN}/models/promising_cross_exp/DRIVEN_CONNECTIVITY.tsv",sep="\t")
d["yield_"]=d.driven_pass/d.scorable

print("=== (1) collinearity of the score with zeta (across pipeline x zeta points) ===")
for cell in ["POD","PEC"]:
    s=d[d.cell==cell]
    for col in ["driven_pass","yield_","directed_path","same_comp"]:
        r,p=spearmanr(s.zeta,s[col])
        print(f"  {cell} Spearman(zeta, {col:13}) = {r:+.2f}  p={p:.2g}")
    print()

ORDER=["P1","P2","P3","V","rawbin_UQperexp"]
LAB={"P1":"P1 raw","P2":"P2 ComBat-seq","P3":"P3 UQ+ComBat","V":"V UQ pooled-Pearson","rawbin_UQperexp":"raw-bin x UQ-perexp"}
ZG=[round(0.01+0.005*i,3) for i in range(19)]
for cell in ["POD","PEC"]:
    s=d[d.cell==cell]
    M=np.full((len(ORDER),len(ZG)),np.nan); A=[["" for _ in ZG] for _ in ORDER]
    for i,lab in enumerate(ORDER):
        for j,z in enumerate(ZG):
            r=s[(s.pipeline==lab)&(abs(s.zeta-z)<1e-9)]
            if len(r): ro=r.iloc[0]; M[i,j]=ro.driven_pass/ro.scorable; A[i][j]=f"{int(ro.driven_pass)}/{int(ro.scorable)}"
    fig,ax=plt.subplots(figsize=(13,3.6))
    cmap=cm.get_cmap("magma").copy(); cmap.set_bad("#e8e8e8")
    im=ax.imshow(M,aspect="auto",cmap=cmap,vmin=0,vmax=0.2)
    ax.set_xticks(range(len(ZG))); ax.set_xticklabels(ZG,rotation=90,fontsize=7)
    ax.set_yticks(range(len(ORDER))); ax.set_yticklabels([LAB[l] for l in ORDER],fontsize=9)
    for i in range(len(ORDER)):
        for j in range(len(ZG)):
            if not np.isnan(M[i,j]): ax.text(j,i,A[i][j],ha="center",va="center",fontsize=6,color="w" if M[i,j]<0.13 else "k")
    ax.set_xlabel("binarisation threshold ζ"); ax.set_title(f"{cell} — driven passes / scorable per pipeline × ζ (grey = did not solve)")
    fig.colorbar(im,ax=ax,fraction=0.025,pad=0.01,label="driven_pass / scorable")
    fig.tight_layout(); fig.savefig(f"{OUT}/fig_driven_yield_{cell}.png",dpi=200); plt.close(fig)
    print(f"wrote fig_driven_yield_{cell}.png")
