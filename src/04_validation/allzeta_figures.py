#!/usr/bin/env python3
"""Figures from the all-zeta validation:
  fig_solvability_lenient_{POD,PEC}.png  — pipeline x zeta heatmap, cell shaded by lenient/scorable
                                            rate (grey = unsolved), annotated L/S.
  fig_contrast_best.png                  — 3 best POD + 3 best PEC (by lenient), stacked Specific(genuine)
                                            vs Nil(default-off) on the >=80% comparable panel.
"""
import os, glob, re, ast
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import cm
ROOT="/projects/mending/Raul"; GN=f"{ROOT}/GlomerulusNetwork"
OUT=f"{GN}/models/promising_cross_exp/pca_comparison"
TAB=pd.read_csv(f"{GN}/models/promising_cross_exp/ALLZETA_VALIDATION.tsv",sep="\t")
TAB=TAB[TAB.Lenient.notna()].copy()
for c in ["Lenient","Scorable","Strict","Specific","Nil"]: TAB[c]=TAB[c].astype(int)
ORDER=["P1","P2","P3","V","rawbin_UQperexp"]
LAB={"P1":"P1 raw","P2":"P2 ComBat-seq","P3":"P3 UQ+ComBat","V":"V UQ pooled-Pearson","rawbin_UQperexp":"raw-bin × UQ-perexp"}
ZGRID=[round(0.01+0.005*i,3) for i in range(19)]  # 0.01..0.10

## ---- (C) heatmaps: pipeline x zeta shaded by lenient/scorable ----
for cell in ["POD","PEC"]:
    d=TAB[TAB.cell==cell]
    M=np.full((len(ORDER),len(ZGRID)),np.nan); ANN=[["" for _ in ZGRID] for _ in ORDER]
    for i,lab in enumerate(ORDER):
        for j,z in enumerate(ZGRID):
            r=d[(d.label==lab)&(abs(d.zeta-z)<1e-9)]
            if len(r):
                ro=r.iloc[0]; M[i,j]=ro.Lenient/ro.Scorable; ANN[i][j]=f"{ro.Lenient}/{ro.Scorable}"
    fig,ax=plt.subplots(figsize=(13,3.6))
    cmap=cm.get_cmap("viridis").copy(); cmap.set_bad("#e8e8e8")
    im=ax.imshow(M,aspect="auto",cmap=cmap,vmin=0,vmax=0.6)
    ax.set_xticks(range(len(ZGRID))); ax.set_xticklabels(ZGRID,rotation=90,fontsize=7)
    ax.set_yticks(range(len(ORDER))); ax.set_yticklabels([LAB[l] for l in ORDER],fontsize=9)
    for i in range(len(ORDER)):
        for j in range(len(ZGRID)):
            if not np.isnan(M[i,j]):
                ax.text(j,i,ANN[i][j],ha="center",va="center",fontsize=6,
                        color="w" if M[i,j]<0.42 else "k")
    ax.set_xlabel("binarisation threshold ζ"); ax.set_title(f"{cell} — lenient/scorable across pipelines × ζ (grey = unsolved)")
    fig.colorbar(im,ax=ax,fraction=0.025,pad=0.01,label="lenient / scorable")
    fig.tight_layout(); fig.savefig(f"{OUT}/fig_solvability_lenient_{cell}.png",dpi=200); plt.close(fig)
    print(f"wrote fig_solvability_lenient_{cell}.png")

## ---- (D) contrast of 3 best POD + 3 best PEC on the >=80% comparable panel ----
def best3(cell):
    d=TAB[TAB.cell==cell].sort_values(["Lenient","Specific"],ascending=False)
    return d.drop_duplicates(["label","zeta"]).head(3)[["label","binmode","zeta"]].values.tolist()
COMBOS={"POD":("Sweep_Podocyte",{"P1":("raw_spearman_perexp_FDR005","raw"),"P2":("combatseq_spearman_perexp_FDR005","combatseq"),"P3":("uqcombat_spearman_perexp_FDR005","uq"),"V":("uqcombat_pearson_pooled_FDR005","uq"),"rawbin_UQperexp":("uqcombat_spearman_perexp_FDR005","raw")}),
        "PEC":("Sweep_PEC",{"P1":("raw_spearman_perexp_FDR005","raw"),"P2":("combatseq_spearman_perexp_FDR005","combatseq"),"P3":("uqcombat_spearman_perexp_FDR005","uq"),"V":("uqcombat_pearson_pooled_FDR005","uq"),"rawbin_UQperexp":("uqcombat_spearman_perexp_FDR005","raw")})}
def isnil(x): return str(x).strip() in ("<nil>","nan","")
def panel80(cell):  # experiments scorable in >=80% of all-zeta models of that cell
    root=COMBOS[cell][0]; seen={}
    for lab,(pkn,bm) in COMBOS[cell][1].items():
        for res in glob.glob(f"{root}/signfix_matrix/{cell.lower()}_{pkn}_BIN{bm}/*/zval_maboss/res.tsv"):
            z=float(re.search(r'_bin([0-9.]+)_maxcl',res).group(1)); t=pd.read_csv(res,sep="\t")
            t=t[t.Status.isin(["PASS","FAIL"])]
            for e in t.Exp.astype(str): seen.setdefault(e,set()).add((lab,z))
    nmod=len({(lab,z) for s in seen.values() for (lab,z) in s})
    return {e for e,s in seen.items() if len(s)>=0.8*nmod}
def contrast_row(cell,lab,bm,z):
    pkn=COMBOS[cell][1][lab][0]; root=COMBOS[cell][0]
    res=glob.glob(f"{root}/signfix_matrix/{cell.lower()}_{pkn}_BIN{bm}/*bin{z}_*/zval_maboss/res.tsv")
    if not res: return None
    t=pd.read_csv(res[0],sep="\t"); t=t[t.Status.isin(["PASS","FAIL"])]
    t=t[t.Exp.astype(str).isin(P80[cell])]
    sp=t[t.Strict_Status=="PASS"]
    spec=int((~sp.Expected_Phenotype.map(isnil)).sum()); nil=int(sp.Expected_Phenotype.map(isnil).sum())
    return dict(cell=cell,model=f"{lab} {bm} ζ{z}",lenient=int((t.Status=="PASS").sum()),scored=len(t),specific=spec,nil=nil)
P80={c:panel80(c) for c in ["POD","PEC"]}
rows=[]
for cell in ["POD","PEC"]:
    for lab,bm,z in best3(cell):
        r=contrast_row(cell,lab,bm,z)
        if r: rows.append(r)
C=pd.DataFrame(rows)
C["other"]=(C.lenient-C.specific-C.nil).clip(lower=0)   # lenient-but-not-strict
fig,ax=plt.subplots(figsize=(11,5))
x=np.arange(len(C))
ax.bar(x,C.specific,color="#2c7fb8",label="Specific-expected (non-nil)")
ax.bar(x,C.nil,bottom=C.specific,color="#d95f0e",label="Nil-expected (all-off-reachable)")
ax.bar(x,C.other,bottom=C.specific+C.nil,color="#cccccc",label="lenient-only (dominant, not strict)")
for i,r in C.iterrows():
    ax.text(i,r.lenient+0.08,f"L={r.lenient}/{r.scored}",ha="center",fontsize=8,fontweight="bold")
ax.set_xticks(x); ax.set_xticklabels([f"{r.cell}\n{r.model}" for _,r in C.iterrows()],fontsize=8)
ax.set_ylabel("passes on ≥80% comparable panel"); ax.legend(frameon=False,fontsize=9,loc="upper right")
ax.set_ylim(0, C.lenient.max()+0.8)
ax.set_title("3 best POD + 3 best PEC (by lenient) — specific vs nil-expected passes on comparable experiments\n"
             "(POD: nil rides a real all-off attractor; PEC: nil is a weak test — asymmetric, do not generalise)")
ax.axvline(2.5,color="grey",ls=":",lw=1)
fig.tight_layout(); fig.savefig(f"{OUT}/fig_contrast_best.png",dpi=200); plt.close(fig)
print("wrote fig_contrast_best.png"); print(C.to_string(index=False))
