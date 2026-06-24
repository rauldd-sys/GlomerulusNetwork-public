#!/usr/bin/env python3
"""Redo the 5-pipeline POD heatmaps with DRUG-perturbation experiments removed.

Mirrors allzeta_figures.py (lenient) + driven_zeta_heatmap.py (driven) EXACTLY, but
drops the drug experiments (panel rows with non-empty 'Drugs' = res.tsv Exp indices)
before tallying. Both metrics use scorable = #(PASS|FAIL) over the NON-drug experiments.
Reads each model's zval_maboss/{res.tsv, network_connected.bnet} (validate_all_zeta output).

Outputs (NEW files, originals untouched):
  fig_solvability_lenient_POD_nodrug.png
  fig_driven_yield_POD_nodrug.png
"""
import glob, re, ast, numpy as np, pandas as pd, networkx as nx
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib import cm
ROOT="/projects/mending/Raul"; GN=f"{ROOT}/GlomerulusNetwork"
OUT=f"{GN}/models/promising_cross_exp/pca_comparison"
PANEL=f"{GN}/data/podocyte_data/validation_data/Pert_genes_val_expanded.tsv"

# drug experiment Exp indices = panel rows with a non-empty Drugs value
_p=pd.read_csv(PANEL,sep="\t").reset_index(drop=True)
DRUG_IDX=sorted(int(i) for i,r in _p.iterrows()
                if str(r.Drugs).strip() not in ("","nan"))
print("dropping drug Exp indices:",DRUG_IDX)

COMBOS=[("raw_spearman_perexp_FDR005","raw","P1"),
        ("combatseq_spearman_perexp_FDR005","combatseq","P2"),
        ("uqcombat_spearman_perexp_FDR005","uq","P3"),
        ("uqcombat_pearson_pooled_FDR005","uq","V"),
        ("uqcombat_spearman_perexp_FDR005","raw","rawbin_UQperexp")]
ORDER=["P1","P2","P3","V","rawbin_UQperexp"]
LAB={"P1":"P1 raw","P2":"P2 ComBat-seq","P3":"P3 UQ+ComBat",
     "V":"V UQ pooled-Pearson","rawbin_UQperexp":"raw-bin x UQ-perexp"}
ZG=[round(0.01+0.005*i,3) for i in range(19)]
ID=re.compile(r"[A-Za-z_][A-Za-z0-9_.\-]*")

def parse(path):
    G=nx.DiGraph()
    for ln in open(path):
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
for pkn,bm,lab in COMBOS:
    for res in glob.glob(f"{ROOT}/Sweep_Podocyte/signfix_matrix/pod_{pkn}_BIN{bm}/*/zval_maboss/res.tsv"):
        z=float(re.search(r'_bin([0-9.]+)_maxcl',res).group(1))
        t=pd.read_csv(res,sep="\t")
        t=t[t.Status.isin(["PASS","FAIL"]) & ~t.Exp.isin(DRUG_IDX)]   # drop drugs
        scor=len(t); lenient=int((t.Status=="PASS").sum())
        # driven: directed path pert->readout in connected net AND PASS
        driven=0
        try:
            G=parse(res.replace("res.tsv","network_connected.bnet")); desc={}
            for _,r in t.iterrows():
                pg=str(r["Perturbation"]).split("=")[0].split(",")[0].strip()
                outs=[o for o in readouts(r["Readouts"]) if o in G]
                if pg not in G or not outs: continue
                if pg not in desc: desc[pg]=nx.descendants(G,pg)
                if any(o in desc[pg] for o in outs) and r["Status"]=="PASS": driven+=1
        except Exception: pass
        rows.append(dict(pipeline=lab,zeta=z,scorable=scor,lenient=lenient,driven=driven))
df=pd.DataFrame(rows)
df.to_csv(f"{GN}/models/promising_cross_exp/ALLZETA_NODRUG_POD.tsv",sep="\t",index=False)

def heat(metric_num, metric_den, cmap_name, vmax, cbar, title, fname):
    M=np.full((len(ORDER),len(ZG)),np.nan); A=[["" for _ in ZG] for _ in ORDER]
    for i,lab in enumerate(ORDER):
        for j,z in enumerate(ZG):
            r=df[(df.pipeline==lab)&(abs(df.zeta-z)<1e-9)]
            if len(r):
                ro=r.iloc[0]
                if ro[metric_den]>0:
                    M[i,j]=ro[metric_num]/ro[metric_den]
                    A[i][j]=f"{int(ro[metric_num])}/{int(ro[metric_den])}"
    fig,ax=plt.subplots(figsize=(13,3.6))
    cmap=cm.get_cmap(cmap_name).copy(); cmap.set_bad("#e8e8e8")
    im=ax.imshow(M,aspect="auto",cmap=cmap,vmin=0,vmax=vmax)
    ax.set_xticks(range(len(ZG))); ax.set_xticklabels(ZG,rotation=90,fontsize=7)
    ax.set_yticks(range(len(ORDER))); ax.set_yticklabels([LAB[l] for l in ORDER],fontsize=9)
    thr=vmax*0.6
    for i in range(len(ORDER)):
        for j in range(len(ZG)):
            if not np.isnan(M[i,j]):
                ax.text(j,i,A[i][j],ha="center",va="center",fontsize=6,
                        color="w" if M[i,j]<thr else "k")
    ax.set_xlabel("binarisation threshold ζ"); ax.set_title(title)
    fig.colorbar(im,ax=ax,fraction=0.025,pad=0.01,label=cbar)
    fig.tight_layout(); fig.savefig(f"{OUT}/{fname}",dpi=200); plt.close(fig)
    print("wrote",fname)

heat("lenient","scorable","viridis",0.6,"lenient / scorable",
     "POD — lenient/scorable across pipelines × ζ (grey = unsolved)",
     "fig_solvability_lenient_POD_nodrug.png")
heat("driven","scorable","magma",0.2,"driven_pass / scorable",
     "POD — driven passes / scorable per pipeline × ζ (grey = did not solve)",
     "fig_driven_yield_POD_nodrug.png")
print("\nper-pipeline summary (no-drug):")
print(df.sort_values(["pipeline","zeta"]).to_string(index=False))
