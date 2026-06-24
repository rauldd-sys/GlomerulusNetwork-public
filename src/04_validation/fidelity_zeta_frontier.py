#!/usr/bin/env python3
"""Justification figure for the zeta-selection rule.

DESeq2 directional recall (fidelity) rises monotonically with zeta (Spearman=+1.000 per
binmode, both cells). Therefore the HIGHEST SOLVABLE zeta = the maximum DESeq2 fidelity the
model can reach while still admitting a Boolean solution. This figure shows, per cell:
  - recall_dir vs zeta curve for each binmode (monotone)
  - the selected (highest-solvable) zeta for every (pkn,binmode) as a dot on its curve
    (= the fidelity each selected model actually achieved)
  - the two winners starred; arrow shows the unreachable higher-fidelity region (no solution)
"""
import pandas as pd, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
GN="/projects/mending/Raul/GlomerulusNetwork"; OUT=f"{GN}/figures"
CONF={"POD":f"{GN}/data/podocyte_data/binarization_validation/confusion_pipelines.csv",
      "PEC":f"{GN}/data/pec_data/binarization_validation/confusion_pipelines.csv"}
SEL={"POD":"/projects/mending/Raul/Sweep_Podocyte/signfix_matrix/SELECTED_pod.tsv",
     "PEC":"/projects/mending/Raul/Sweep_PEC/signfix_matrix/SELECTED_pec.tsv"}
BINS=["raw","combatseq","uq","uqcombat","uqlog"]
BCOL=dict(zip(BINS,["#4477AA","#EE6677","#228833","#CCBB44","#AA3377"]))
WIN={"POD":[("uqlog",0.035,"gold","top lenient"),("raw",0.020,"red","top driven")],
     "PEC":[("uqcombat",0.025,"gold","top lenient"),("uqcombat",0.045,"red","top driven")]}

fig,axs=plt.subplots(1,2,figsize=(15,6),sharey=True)
for k,cell in enumerate(["POD","PEC"]):
    ax=axs[k]
    d=pd.read_csv(CONF[cell]); d["recall_dir"]=d[["recall_up","recall_down"]].mean(axis=1)
    sel=pd.read_csv(SEL[cell],sep="\t")
    look={(r.pipeline,round(r.zeta,3)):r.recall_dir for _,r in d.iterrows()}
    for bm in BINS:
        g=d[d.pipeline==bm].sort_values("zeta")
        ax.plot(g.zeta,g.recall_dir,"-",color=BCOL[bm],lw=1.4,alpha=0.85,label=bm,zorder=2)
        s=sel[sel.binmode==bm]
        ys=[look.get((bm,round(z,3)),np.nan) for z in s.zeta]
        ax.scatter(s.zeta,ys,s=42,color=BCOL[bm],edgecolors="k",linewidths=0.4,zorder=4)
    for bm,z,col,lab in WIN[cell]:
        y=look.get((bm,round(z,3)),np.nan)
        ax.scatter([z],[y],marker="*",s=560,c=col,edgecolors="k",linewidths=1.1,zorder=6)
        ax.annotate(f"{lab}\n{bm} ζ{z:g}\nfidelity={y:.2f}",(z,y),textcoords="offset points",
                    xytext=(8,-34),fontsize=7,color="k",
                    arrowprops=dict(arrowstyle="-",color="grey",lw=0.6))
    ax.axhline(d.recall_dir.median(),color="grey",ls=":",lw=0.9)
    ax.text(0.1,d.recall_dir.median()+0.01,f"median fidelity {d.recall_dir.median():.2f}",
            fontsize=7,color="grey",ha="right")
    ax.set_xlabel("binarisation threshold ζ"); ax.set_ylabel("DESeq2 directional recall (fidelity)")
    ax.set_title(f"{cell} — fidelity rises monotonically with ζ (Spearman=+1.00)\n"
                 f"dots = selected (highest-solvable) ζ per model = max fidelity that still solves",fontsize=9)
    ax.legend(title="binmode",fontsize=7,loc="upper left")
fig.suptitle("Why highest-solvable ζ is the principled choice: it is the maximum DESeq2 fidelity "
             "subject to the model being solvable\n(higher ζ → higher fidelity but NO Boolean solution)",fontsize=11)
fig.tight_layout(); fig.savefig(f"{OUT}/fig_fidelity_zeta_frontier.png",dpi=200); plt.close(fig)
print("wrote fig_fidelity_zeta_frontier.png")
