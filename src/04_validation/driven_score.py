#!/usr/bin/env python3
"""Structural-causal validation score for every selected model (89/90 per cell), from the existing
solution_connected.bnet + validation/connected/folded/res_maboss.tsv (no re-run).

Per model, over its scorable experiments:
  same_comp     : perturbed gene and >=1 readout in the same weakly-connected component
  directed_path : >=1 readout reachable from the perturbed gene by a directed path (network can drive it)
  driven_pass   : directed_path AND the experiment passes (network drives it AND it validates)
Scores:
  yield      = driven_pass / scorable          (how much of the panel is genuinely validated)
  precision  = driven_pass / directed_path      (when the network CAN drive, how often it does; min 3 paths)
  wiring     = directed_path / scorable          (how often pert is even wired to its readout)
"""
import glob, re, ast
import networkx as nx, pandas as pd
ROOT="/projects/mending/Raul"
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
            if t in ("and","or","not"): continue
            G.add_edge(t,tgt)
    return G
def readouts(s):
    try: return list(ast.literal_eval(s).keys())
    except: return []
rows=[]
for cell,root in [("POD","Sweep_Podocyte"),("PEC","Sweep_PEC")]:
    sel=pd.read_csv(f"{root}/signfix_matrix/SELECTED_{cell.lower()}.tsv",sep="\t")
    for _,m in sel.iterrows():
        md=m["model_dir"]; bnet=f"{md}/solution_connected.bnet"
        res=f"{md}/validation/connected/folded/res_maboss.tsv"
        try: G=parse(bnet); t=pd.read_csv(res,sep="\t")
        except: continue
        t=t[t.Status.isin(["PASS","FAIL"])]
        if not len(t): continue
        wcc={n:i for i,c in enumerate(nx.weakly_connected_components(G)) for n in c}
        desc={}; sc=sm=dp=dpp=0
        for _,r in t.iterrows():
            pg=str(r["Perturbation"]).split("=")[0].split(",")[0].strip()
            outs=[o for o in readouts(r["Readouts"]) if o in G]
            if pg not in G or not outs: continue
            sc+=1
            if any(wcc.get(o)==wcc.get(pg) for o in outs): sm+=1
            if pg not in desc: desc[pg]=nx.descendants(G,pg)
            if any(o in desc[pg] for o in outs):
                dp+=1
                if r["Status"]=="PASS": dpp+=1
        rows.append(dict(cell=cell,pkn=m["pkn"],binmode=m["binmode"],zeta=m["zeta"],
                         scorable=sc,same_comp=sm,directed_path=dp,driven_pass=dpp,
                         yield_=round(dpp/sc,3) if sc else 0,
                         precision=round(dpp/dp,3) if dp>=3 else None,
                         wiring=round(dp/sc,3) if sc else 0))
df=pd.DataFrame(rows)
df.to_csv(f"{ROOT}/GlomerulusNetwork/models/promising_cross_exp/DRIVEN_SCORE.tsv",sep="\t",index=False)
print(f"computed for {len(df)} models ({(df.cell=='POD').sum()} POD / {(df.cell=='PEC').sum()} PEC)\n")
for cell in ["POD","PEC"]:
    d=df[df.cell==cell]
    print(f"===== {cell}: driven_pass distribution: "+", ".join(f"{k}:{v}" for k,v in d.driven_pass.value_counts().sort_index().items()))
    print(f"      directed_path median {d.directed_path.median():.0f} (max {d.directed_path.max()}); same_comp median {d.same_comp.median():.0f}")
    print(f"  -- top 6 by YIELD (driven_pass/scorable) --")
    print(d.sort_values(["driven_pass","yield_"],ascending=False).head(6)[["pkn","binmode","zeta","scorable","same_comp","directed_path","driven_pass","yield_","precision","wiring"]].to_string(index=False))
print("\nwrote DRIVEN_SCORE.tsv")
