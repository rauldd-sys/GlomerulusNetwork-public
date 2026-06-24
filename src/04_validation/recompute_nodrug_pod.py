#!/usr/bin/env python3
"""Recompute POD validation metrics with DRUG-perturbation experiments removed.

Drug experiments = rows of the expanded panel (Pert_genes_val_expanded.tsv) whose
'Drugs' column is non-empty. They are matched to res_maboss rows by the 'Exp' ROW INDEX
(res_maboss is row-aligned 1:1 with the panel; matching by gene is WRONG because the
expanded panel has several experiments perturbing the same gene, only some drug-treated).
Metrics recomputed per model:
  lenient = PASS / scorable           (over non-drug scorable experiments)
  driven  = driven_pass / scorable    (directed path pert->readout AND PASS; solution_connected.bnet)
Reports with-drug vs no-drug: medians, SDs, and the top-lenient / top-driven winners.
"""
import re, json, ast, numpy as np, pandas as pd, networkx as nx
GN="/projects/mending/Raul/GlomerulusNetwork"
SEL="/projects/mending/Raul/Sweep_Podocyte/signfix_matrix/SELECTED_pod.tsv"
PANEL=f"{GN}/data/podocyte_data/validation_data/Pert_genes_val_expanded.tsv"

# --- drug experiment ROW INDICES (programmatic, matched by panel row = res_maboss Exp) ---
panel=pd.read_csv(PANEL,sep="\t").reset_index(drop=True)
drug=panel[panel.Drugs.notna() & (panel.Drugs.astype(str).str.strip().isin(["",""])==False)
           & (panel.Drugs.astype(str).str.strip()!="nan")]
DRUG_IDX=sorted(int(i) for i in drug.index)
print("DRUG experiments removed (panel row = res_maboss Exp index):")
for i in DRUG_IDX:
    print(f"  Exp {i}: {panel.Perturbed[i]}  drug={panel.Drugs[i]}")
print()

def parse_net(p):
    G=nx.DiGraph()
    for ln in open(p):
        ln=ln.strip()
        if "," not in ln or ln.startswith("#"): continue
        t,rule=ln.split(",",1); t=t.strip(); G.add_node(t)
        if rule.strip() in ("0","1"): continue
        for m in re.finditer(r"[A-Za-z_][A-Za-z0-9_.\-]*",rule):
            tok=m.group(0)
            if tok in ("and","or","not"): continue
            G.add_edge(tok,t)
    return G
def readouts(s):
    try: return list(ast.literal_eval(s).keys())
    except Exception: return []

sel=pd.read_csv(SEL,sep="\t")
rows=[]
for _,m in sel.iterrows():
    md=m.model_dir
    try:
        t=pd.read_csv(f"{md}/validation/connected/folded/res_maboss.tsv",sep="\t")
        G=parse_net(f"{md}/solution_connected.bnet")
    except Exception: continue
    t=t[t.Status.isin(["PASS","FAIL"])].copy()
    t["drug"]=t.Exp.isin(DRUG_IDX)
    wcc={n:i for i,c in enumerate(nx.weakly_connected_components(G)) for n in c}
    desc={}
    def metrics(sub):
        sc=dp=dpp=lp=0
        for _,r in sub.iterrows():
            pg=str(r["Perturbation"]).split("=")[0].split(",")[0].strip()
            outs=[o for o in readouts(r["Readouts"]) if o in G]
            if pg not in G or not outs: continue
            sc+=1; lp+=(r.Status=="PASS")
            if pg not in desc: desc[pg]=nx.descendants(G,pg)
            if any(o in desc[pg] for o in outs):
                dp+=1; dpp+=(r.Status=="PASS")
        return sc,lp,dpp
    sc_all,lp_all,dpp_all=metrics(t)
    sc_nd,lp_nd,dpp_nd=metrics(t[~t.drug])
    rows.append(dict(pkn=m.pkn,binmode=m.binmode,zeta=m.zeta,
        scor_all=sc_all,len_all=lp_all/sc_all if sc_all else np.nan,drv_all=dpp_all/sc_all if sc_all else np.nan,
        scor_nd=sc_nd, len_nd=lp_nd/sc_nd if sc_nd else np.nan, drv_nd=dpp_nd/sc_nd if sc_nd else np.nan,
        n_drug_dropped=sc_all-sc_nd))
df=pd.DataFrame(rows)

def summ(col):
    x=df[col].dropna(); return f"median={x.median():.3f} SD={x.std(ddof=1):.3f} max={x.max():.3f} n={len(x)}"
print("==================== POD validation: WITH vs WITHOUT drug experiments ====================")
print(f"drug experiments dropped per model: median {df.n_drug_dropped.median():.0f} (max {df.n_drug_dropped.max()})\n")
for metric,a,b in [("LENIENT","len_all","len_nd"),("DRIVEN","drv_all","drv_nd")]:
    print(f"--- {metric} / scorable ---")
    print(f"  WITH drug : {summ(a)}")
    print(f"  NO   drug : {summ(b)}")
    for tag,col in [("WITH",a),("NO",b)]:
        w=df.sort_values(col,ascending=False).iloc[0]
        print(f"  top ({tag} drug): {w.pkn}/{w.binmode}/z{w.zeta:g} = {w[col]:.3f}")
    print()
df.to_csv(f"{GN}/models/promising_cross_exp/POD_NODRUG_METRICS.tsv",sep="\t",index=False)
print(f"wrote {GN}/models/promising_cross_exp/POD_NODRUG_METRICS.tsv")
