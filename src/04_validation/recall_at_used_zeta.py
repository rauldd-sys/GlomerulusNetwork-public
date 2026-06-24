#!/usr/bin/env python3
"""Do the actually-used (top/carried) models sit at a high-enough DESeq2 concordance?
Plots DESeq2 directional recall(ζ) per binarisation, marks the pooled-mean (binfidelity headline),
and overlays the ζ the top/carried models actually use — which solvability forces low."""
import pandas as pd, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
GN="/projects/mending/Raul/GlomerulusNetwork"; OUT=f"{GN}/models/promising_cross_exp/pca_comparison"
conf={"POD":pd.read_csv(f"{GN}/data/podocyte_data/binarization_validation/confusion_pipelines.csv"),
      "PEC":pd.read_csv(f"{GN}/data/pec_data/binarization_validation/confusion_pipelines.csv")}
for c in conf.values(): c["recall"]=(c.recall_up+c.recall_down)/2
BMC={"raw":"#1b9e77","combatseq":"#d95f02","uq":"#7570b3"}
# (cell, binmode, zeta, label) of the actually-used models
USED={"POD":[("uq",0.02,"P3 top-lenient"),("raw",0.015,"P1 genuine"),("combatseq",0.02,"carried")],
      "PEC":[("raw",0.01,"P1 top-genuine"),("combatseq",0.045,"P2"),("raw",0.06,"rawbin×UQ")]}
fig,axes=plt.subplots(1,2,figsize=(13,5))
for ax,cell in zip(axes,["POD","PEC"]):
    d=conf[cell]
    for bm in ["raw","combatseq","uq"]:
        g=d[d.pipeline==bm].sort_values("zeta")
        ax.plot(g.zeta,g.recall,color=BMC[bm],lw=2,label=bm)
        ax.axhline(g.recall.mean(),color=BMC[bm],ls=":",lw=1,alpha=.6)  # pooled mean
    for bm,z,lab in USED[cell]:
        r=d[(d.pipeline==bm)&(abs(d.zeta-z)<1e-9)].recall
        if len(r):
            ax.scatter([z],[r.iloc[0]],s=130,marker="*",color=BMC[bm],edgecolor="k",lw=.8,zorder=5)
            ax.annotate(f"{lab}\n{r.iloc[0]:.2f}",(z,r.iloc[0]),textcoords="offset points",
                        xytext=(6,-2),fontsize=7)
    ax.axvspan(0.01,0.05 if cell=="POD" else 0.075,color="grey",alpha=0.10)
    ax.text(0.03 if cell=="POD" else 0.04,0.05,"solvable ζ band",fontsize=8,color="grey")
    ax.set_xlabel("binarisation threshold ζ"); ax.set_ylabel("DESeq2 directional recall")
    ax.set_title(f"{cell}: concordance rises with ζ, but models are forced to low ζ\n(dotted = pooled-mean 'headline'; ★ = used models)")
    ax.legend(frameon=False,fontsize=8,title="binarisation",loc="upper left"); ax.set_ylim(0,1)
fig.suptitle("DESeq2 concordance at the ζ the inferred models actually use",fontsize=12)
fig.tight_layout(rect=[0,0,1,0.95]); fig.savefig(f"{OUT}/fig_recall_at_used_zeta.png",dpi=200); plt.close(fig)
print("wrote fig_recall_at_used_zeta.png")
