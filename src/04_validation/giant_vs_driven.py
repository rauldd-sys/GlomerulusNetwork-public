import re,pandas as pd,networkx as nx,numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
GN="GlomerulusNetwork"
ID=re.compile(r"[A-Za-z_][A-Za-z0-9_.\-]*")
def giant(p):
    G=nx.DiGraph()
    for ln in open(p):
        ln=ln.strip()
        if "," not in ln or ln.startswith("#"): continue
        t,r=ln.split(",",1); t=t.strip(); G.add_node(t)
        if r.strip() in("0","1"): continue
        for m in ID.finditer(r):
            x=m.group(0)
            if x not in("and","or","not"): G.add_edge(x,t)
    return max((len(c) for c in nx.weakly_connected_components(G)),default=0)
ds=pd.read_csv(f"{GN}/models/promising_cross_exp/DRIVEN_SCORE.tsv",sep="\t"); ds["zeta"]=ds.zeta.round(3)
sel=pd.read_csv("Sweep_Podocyte/signfix_matrix/SELECTED_pod.tsv",sep="\t"); sel["zeta"]=sel.zeta.round(3)
m=ds[ds.cell=="POD"].merge(sel[["pkn","binmode","zeta","model_dir"]],on=["pkn","binmode","zeta"],how="left").dropna(subset=["model_dir"])
m["giant"]=m.model_dir.map(lambda d: giant(f"{d}/solution_connected.bnet"))
print("POD selected: n=",len(m))
import numpy as np
fig,ax=plt.subplots(1,2,figsize=(12,4.8))
for k,(col,ylab) in enumerate([("giant","giant component (nodes)"),("directed_path","directed-path (testable) experiments")]):
    levels=sorted(m.driven_pass.unique())
    data=[m[m.driven_pass==l][col].values for l in levels]
    ax[k].boxplot(data,whis=1.5,labels=[f"{l}\n(n={len(d)})" for l,d in zip(levels,data)])
    for i,d in enumerate(data,1): ax[k].scatter(np.random.normal(i,0.06,len(d)),d,s=14,alpha=0.5,color="#2c7fb8")
    sp=m[["driven_pass",col]].corr(method="spearman").iloc[0,1]
    ax[k].set_xlabel("driven passes"); ax[k].set_ylabel(ylab); ax[k].set_title(f"{ylab.split('(')[0].strip()} vs driven (Spearman {sp:+.2f})")
fig.suptitle("POD selected models (n=98): structure vs driven-pass level")
fig.tight_layout(rect=[0,0,1,0.95]); fig.savefig(f"{GN}/models/promising_cross_exp/pca_comparison/fig_giant_by_driven_POD.png",dpi=200); plt.close(fig)
print("Spearman(giant,driven)=%.2f  Spearman(directed_path,driven)=%.2f"%(m[["giant","driven_pass"]].corr('spearman').iloc[0,1], m[["directed_path","driven_pass"]].corr('spearman').iloc[0,1]))
print("giant median by driven level:"); print(m.groupby("driven_pass").giant.median())
print("wrote fig_giant_by_driven_POD.png")
