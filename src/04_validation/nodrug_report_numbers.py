#!/usr/bin/env python3
"""Exact no-drug numbers for the report (POD; PEC where a range is needed).

Per selected model (highest-solvable zeta), drug experiments dropped by res Exp index
(panel rows with non-empty Drugs). Definitions match driven_score.py / driven_connectivity.py.
Reports:
  (1) X-of-98 POD models with ZERO driven passes
  (2) POD-only Spearman(lenient_rate, driven_yield) rho + p
  (3) % of lenient passes that are perturbation-driven (pooled), POD and PEC
  (4) median directed-path (testable) experiments per POD model
  (5) top-driven pair edge overlap (Jaccard, solution_connected.bnet) - best vs best-from-different-PKN
"""
import re, ast, numpy as np, pandas as pd, networkx as nx
from scipy.stats import spearmanr
GN="/projects/mending/Raul/GlomerulusNetwork"
SEL={"POD":"/projects/mending/Raul/Sweep_Podocyte/signfix_matrix/SELECTED_pod.tsv",
     "PEC":"/projects/mending/Raul/Sweep_PEC/signfix_matrix/SELECTED_pec.tsv"}
PANEL={"POD":f"{GN}/data/podocyte_data/validation_data/Pert_genes_val_expanded.tsv",
       "PEC":f"{GN}/data/pec_data/validation_data/Pert_genes_val_PEC_expanded.tsv"}
ID=re.compile(r"[A-Za-z_][A-Za-z0-9_.\-]*")
def drug_idx(p):
    try:
        d=pd.read_csv(p,sep="\t").reset_index(drop=True)
        return {int(i) for i,r in d.iterrows() if "Drugs" in d.columns and str(r.Drugs).strip() not in ("","nan")}
    except Exception: return set()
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

per={}
for cell in ["POD","PEC"]:
    drop=drug_idx(PANEL[cell]); rows=[]
    for _,m in pd.read_csv(SEL[cell],sep="\t").iterrows():
        try:
            t=pd.read_csv(f"{m.model_dir}/validation/connected/folded/res_maboss.tsv",sep="\t")
            G=parse(f"{m.model_dir}/solution_connected.bnet")
        except Exception: continue
        t=t[t.Status.isin(["PASS","FAIL"]) & ~t.Exp.isin(drop)]
        if not len(t): continue
        lenient=int((t.Status=="PASS").sum()); scor=len(t)
        desc={}; dscor=dp=dpass=0
        for _,r in t.iterrows():
            pg=str(r["Perturbation"]).split("=")[0].split(",")[0].strip()
            outs=[o for o in readouts(r["Readouts"]) if o in G]
            if pg not in G or not outs: continue
            dscor+=1
            if pg not in desc: desc[pg]=nx.descendants(G,pg)
            if any(o in desc[pg] for o in outs):
                dp+=1
                if r.Status=="PASS": dpass+=1
        rows.append(dict(pkn=m.pkn,binmode=m.binmode,zeta=m.zeta,model_dir=m.model_dir,
            lenient=lenient,scor=scor,driven_scor=dscor,directed_path=dp,driven_pass=dpass,
            lenient_rate=lenient/scor,driven_yield=dpass/dscor if dscor else 0.0))
    per[cell]=pd.DataFrame(rows)

P=per["POD"]; E=per["PEC"]
print("==================== NO-DRUG REPORT NUMBERS ====================\n")
# (1)
zero=(P.driven_pass==0).sum()
print(f"(1) POD models with ZERO driven passes: {zero}/{len(P)}  ({100*zero/len(P):.0f}%)")
# (2)
r,p=spearmanr(P.lenient_rate,P.driven_yield)
print(f"(2) POD-only Spearman(lenient_rate, driven_yield): rho={r:+.3f}  p={p:.3g}  (n={len(P)})")
# (3)
for cell,D in [("POD",P),("PEC",E)]:
    pooled=100*D.driven_pass.sum()/D.lenient.sum() if D.lenient.sum() else float('nan')
    perm=(D.driven_pass/D.lenient.replace(0,np.nan))
    print(f"(3) {cell}: perturbation-driven share of lenient passes = {pooled:.0f}% pooled "
          f"(per-model median {100*perm.median():.0f}%);  total driven {int(D.driven_pass.sum())}/{int(D.lenient.sum())} lenient")
# (4)
print(f"(4) POD median directed-path (testable) experiments per model: {P.directed_path.median():.0f} "
      f"(mean {P.directed_path.mean():.1f}, max {P.directed_path.max()})")
# (5) top-driven pair edge overlap
P2=P.sort_values(["driven_yield","driven_pass"],ascending=False).reset_index(drop=True)
best=P2.iloc[0]
diff=P2[P2.pkn!=best.pkn].iloc[0]
def edges(md):
    G=parse(f"{md}/solution_connected.bnet"); return set(G.edges())
ea,eb=edges(best.model_dir),edges(diff.model_dir)
jac=len(ea&eb)/len(ea|eb) if (ea|eb) else 0
print(f"(5) top-driven (no-drug): best = {best.pkn}/{best.binmode}/z{best.zeta:g} "
      f"(driven {int(best.driven_pass)}/{int(best.driven_scor)}, yield {best.driven_yield:.3f})")
print(f"    best-from-different-PKN = {diff.pkn}/{diff.binmode}/z{diff.zeta:g} "
      f"(driven {int(diff.driven_pass)}/{int(diff.driven_scor)}, yield {diff.driven_yield:.3f})")
print(f"    edge Jaccard (solution_connected.bnet) = {jac:.3f}  ({len(ea&eb)} shared / {len(ea|eb)} union)")
print("\n  (top-3 driven no-drug for context:)")
print(P2.head(3)[["pkn","binmode","zeta","driven_pass","driven_scor","driven_yield"]].to_string(index=False))
