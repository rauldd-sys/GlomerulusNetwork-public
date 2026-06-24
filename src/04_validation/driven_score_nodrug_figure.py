#!/usr/bin/env python3
"""Driven-pass validation figure, DRUG-perturbation experiments removed (POD only; PEC has none).

Per selected model (highest-solvable zeta), recomputed from res_maboss + solution_connected.bnet
after dropping the drug experiments (panel rows with non-empty 'Drugs' = res Exp indices):
  A: distribution of driven passes per model (directed pert->readout AND PASS)
  B: driven yield (driven_pass / driven-scorable) vs lenient pass rate (lenient / scorable)
Definitions match driven_score.py. Titles are descriptive only.
Output: fig_driven_score_nodrug.png  (new file; original untouched)
"""
import re, ast, numpy as np, pandas as pd, networkx as nx
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import spearmanr
GN="/projects/mending/Raul/GlomerulusNetwork"; OUT=f"{GN}/models/promising_cross_exp/pca_comparison"
SEL={"POD":"/projects/mending/Raul/Sweep_Podocyte/signfix_matrix/SELECTED_pod.tsv",
     "PEC":"/projects/mending/Raul/Sweep_PEC/signfix_matrix/SELECTED_pec.tsv"}
PANEL={"POD":f"{GN}/data/podocyte_data/validation_data/Pert_genes_val_expanded.tsv",
       "PEC":f"{GN}/data/pec_data/validation_data/Pert_genes_val_PEC_expanded.tsv"}

def drug_idx(path):
    try:
        p=pd.read_csv(path,sep="\t").reset_index(drop=True)
        if "Drugs" not in p.columns: return set()
        return {int(i) for i,r in p.iterrows() if str(r.Drugs).strip() not in ("","nan")}
    except Exception: return set()

ID=re.compile(r"[A-Za-z_][A-Za-z0-9_.\-]*")
def parse(p):
    G=nx.DiGraph()
    for ln in open(p):
        ln=ln.strip()
        if "," not in ln or ln.startswith("#"): continue
        tgt,rule=ln.split(",",1); tgt=tgt.strip(); G.add_node(tgt)
        if rule.strip() in ("0","1"): continue
        for m in ID.finditer(rule):
            t=m.group(0)
            if t not in ("and","or","not"): G.add_edge(t,tgt)
    return G
def readouts(s):
    try: return list(ast.literal_eval(s).keys())
    except Exception: return []

rows=[]
for cell in ["POD","PEC"]:
    dropExp=drug_idx(PANEL[cell])
    for _,m in pd.read_csv(SEL[cell],sep="\t").iterrows():
        try:
            t=pd.read_csv(f"{m.model_dir}/validation/connected/folded/res_maboss.tsv",sep="\t")
            G=parse(f"{m.model_dir}/solution_connected.bnet")
        except Exception: continue
        t=t[t.Status.isin(["PASS","FAIL"]) & ~t.Exp.isin(dropExp)]
        if not len(t): continue
        lenient=int((t.Status=="PASS").sum()); scor_len=len(t)
        desc={}; dscor=dpass=0
        for _,r in t.iterrows():
            pg=str(r["Perturbation"]).split("=")[0].split(",")[0].strip()
            outs=[o for o in readouts(r["Readouts"]) if o in G]
            if pg not in G or not outs: continue
            dscor+=1
            if pg not in desc: desc[pg]=nx.descendants(G,pg)
            if any(o in desc[pg] for o in outs) and r.Status=="PASS": dpass+=1
        rows.append(dict(cell=cell,driven_pass=dpass,
                         driven_yield=dpass/dscor if dscor else 0.0,
                         lenient_rate=lenient/scor_len if scor_len else np.nan))
ds=pd.DataFrame(rows)

COL={"POD":"#2c7fb8","PEC":"#d95f02"}
fig,ax=plt.subplots(1,2,figsize=(12,4.8))
mx=int(ds.driven_pass.max()); bins=np.arange(-0.5,mx+1.5)
for cell in ["POD","PEC"]:
    v=ds[ds.cell==cell].driven_pass
    ax[0].hist(v,bins=bins,alpha=0.6,color=COL[cell],label=f"{cell} (n={len(v)})",edgecolor="k",lw=0.4)
ax[0].set_xticks(range(mx+1))
ax[0].set_xlabel("driven passes per model"); ax[0].set_ylabel("number of models")
ax[0].set_title("Driven passes per model"); ax[0].legend(frameon=False)
for cell in ["POD","PEC"]:
    d=ds[ds.cell==cell].dropna(subset=["lenient_rate"])
    ax[1].scatter(d.lenient_rate,d.driven_yield,c=COL[cell],s=40,edgecolor="k",lw=0.3,alpha=0.8,label=cell)
ax[1].set_xlabel("lenient pass rate"); ax[1].set_ylabel("driven yield (driven passes / scorable)")
ax[1].set_title("Driven yield vs lenient pass rate"); ax[1].legend(frameon=False)
r,p=spearmanr(ds.lenient_rate.fillna(0),ds.driven_yield)
ax[1].text(0.02,0.95,f"Spearman r={r:+.2f}",transform=ax[1].transAxes,fontsize=9,va="top")
fig.suptitle("Per-model driven-pass and lenient validation (podocyte and PEC)",fontsize=12)
fig.tight_layout(rect=[0,0,1,0.95])
fig.savefig(f"{OUT}/fig_driven_score_nodrug.png",dpi=200); plt.close(fig)
print("wrote fig_driven_score_nodrug.png")
print(f"Spearman(lenient_rate, driven_yield) = {r:+.3f} (p={p:.3g})")
print(ds.groupby('cell').agg(n=('driven_pass','size'),drv_max=('driven_pass','max'),
      drv_mean=('driven_pass','mean'),len_med=('lenient_rate','median')).to_string())
