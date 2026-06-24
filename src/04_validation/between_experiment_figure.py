#!/usr/bin/env python3
"""Visual proof that validation varies far more BETWEEN EXPERIMENTS than BETWEEN MODELS.

Per cell: each experiment as a lollipop = its lenient pass rate across the models that can
test it (sorted high->low), dot coloured by how many models test it. The grey horizontal
band is the BETWEEN-MODEL spread (per-model pass-rate mean +- SD) — narrow by comparison.
Experiments fan out ~0-90%; models cluster in a thin band.
"""
import pandas as pd, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib import cm
GN="/projects/mending/Raul/GlomerulusNetwork"; OUT=f"{GN}/figures"
SEL={"POD":"/projects/mending/Raul/Sweep_Podocyte/signfix_matrix/SELECTED_pod.tsv",
     "PEC":"/projects/mending/Raul/Sweep_PEC/signfix_matrix/SELECTED_pec.tsv"}

def matrix(cell):
    sel=pd.read_csv(SEL[cell],sep="\t"); recs=[]
    for _,m in sel.iterrows():
        try: t=pd.read_csv(f"{m.model_dir}/validation/connected/folded/res_maboss.tsv",sep="\t")
        except: continue
        t=t[t.Status.isin(["PASS","FAIL"])]
        for _,r in t.iterrows():
            recs.append((f"{m.pkn}/{m.binmode}",str(r.Perturbation),1 if r.Status=="PASS" else 0))
    return pd.DataFrame(recs,columns=["model","exp","pass"])

fig,axs=plt.subplots(1,2,figsize=(15,6.5))
for ax,cell in zip(axs,["POD","PEC"]):
    df=matrix(cell)
    ex=df.groupby("exp")["pass"].agg(rate="mean",n="size").sort_values("rate",ascending=False)
    mod=df.groupby("model")["pass"].mean()
    mm,ms=mod.mean(),mod.std(ddof=1); es=ex.rate.std(ddof=1)
    x=np.arange(len(ex))
    # between-model band
    ax.axhspan(mm-ms,mm+ms,color="0.6",alpha=0.30,zorder=0)
    ax.axhline(mm,color="0.4",ls="--",lw=1,zorder=1)
    ax.text(len(ex)-0.5,mm,f" models: {mm:.2f}±{ms:.2f}",va="center",ha="right",fontsize=8,color="0.25")
    # experiment lollipops
    ax.vlines(x,0,ex.rate.values,color="#bbb",lw=1,zorder=2)
    sc=ax.scatter(x,ex.rate.values,c=ex.n.values,cmap="viridis",s=70,edgecolors="k",
                  linewidths=0.4,zorder=3)
    ax.set_xticks(x); ax.set_xticklabels(ex.index,rotation=90,fontsize=6.5)
    ax.set_ylim(-0.03,1.0); ax.set_ylabel("lenient pass rate")
    ax.set_title(f"{cell}: experiment spread (SD={es:.2f}) ≫ model spread (SD={ms:.2f})  ~{es/ms:.1f}× SD, "
                 f"~{(es/ms)**2:.0f}× var",fontsize=9)
    cb=plt.colorbar(sc,ax=ax,fraction=0.045,pad=0.02); cb.set_label("# models testing it",fontsize=8)
fig.suptitle("Validation outcome is governed by the EXPERIMENT, not the model "
             "(each dot = one experiment's pass rate; grey band = between-model spread)",fontsize=11)
fig.tight_layout(); fig.savefig(f"{OUT}/fig_between_experiment_vs_model.png",dpi=200); plt.close(fig)
print("wrote fig_between_experiment_vs_model.png")
