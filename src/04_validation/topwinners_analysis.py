#!/usr/bin/env python3
"""Top lenient / top driven winners: stats, topology, similarity.

For each cell (POD, PEC):
  * rank all solved (pkn,binmode) models (each at its highest solvable zeta) by
      lenient/scorable  (VALIDATION_SUMMARY, connected/folded/maboss)
      driven_pass/scorable  (DRIVEN_SCORE.tsv, yield_)
  * report median +/- SD (and IQR) of both metrics across the whole model set,
    and how far the best model sits above the median (in SD units)
  * parse the validated network (validation/_folded/conn_folded.bnet) of the
    top-lenient and top-driven model and compute node/edge Jaccard similarity.

Writes models/promising_cross_exp/TOPWINNERS_STATS.tsv and prints a full report.
"""
import re, pandas as pd, numpy as np

GN="/projects/mending/Raul/GlomerulusNetwork"
VS={"POD":"/projects/mending/Raul/Sweep_Podocyte/signfix_matrix/VALIDATION_SUMMARY_pod.tsv",
    "PEC":"/projects/mending/Raul/Sweep_PEC/signfix_matrix/VALIDATION_SUMMARY_pec.tsv"}
SEL={"POD":"/projects/mending/Raul/Sweep_Podocyte/signfix_matrix/SELECTED_pod.tsv",
     "PEC":"/projects/mending/Raul/Sweep_PEC/signfix_matrix/SELECTED_pec.tsv"}
ds=pd.read_csv(f"{GN}/models/promising_cross_exp/DRIVEN_SCORE.tsv",sep="\t")

def parse_bnet(path):
    """Return (nodes:set, edges:set[(reg,tgt,sign)]) from a .bnet file."""
    nodes=set(); edges=set()
    for ln in open(path):
        ln=ln.strip()
        if not ln or ln.startswith("#") or ln.lower().startswith("targets"): continue
        if "," not in ln: continue
        tgt,rhs=ln.split(",",1); tgt=tgt.strip()
        nodes.add(tgt)
        for neg,reg in re.findall(r"(!?)\s*([A-Za-z_]\w*)", rhs):
            if reg in ("0","1"): continue
            nodes.add(reg)
            edges.add((reg,tgt,"-" if neg=="!" else "+"))
    return nodes,edges

def jac(a,b):
    return (len(a&b)/len(a|b)) if (a|b) else float("nan")

rows=[]; report=[]
for cell in ["POD","PEC"]:
    v=pd.read_csv(VS[cell],sep="\t")
    v=v[(v.variant=="connected")&(v.fold=="folded")&(v.engine=="maboss")].copy()
    v["lenient_frac"]=v.Lenient/v.Scorable
    d=ds[ds.cell==cell].copy()                 # has yield_=driven_pass/scorable
    sel=pd.read_csv(SEL[cell],sep="\t")[["pkn","binmode","model_dir"]]

    # ---- stats across all models tested ----
    L=v.lenient_frac.dropna(); Y=d.yield_.dropna()
    def stat(x): return dict(n=len(x),median=x.median(),mean=x.mean(),sd=x.std(ddof=1),
                             iqr=x.quantile(.75)-x.quantile(.25),mx=x.max())
    sL,sY=stat(L),stat(Y)

    tl=v.sort_values("lenient_frac",ascending=False).iloc[0]
    td=d.sort_values("yield_",ascending=False).iloc[0]
    z_l=(tl.lenient_frac-sL["median"])/sL["sd"]
    z_d=(td.yield_      -sY["median"])/sY["sd"]

    report.append(f"\n================= {cell} =================")
    report.append(f"models tested: lenient n={sL['n']}, driven n={sY['n']}")
    report.append(f"LENIENT/scorable across models: median={sL['median']:.3f}  SD={sL['sd']:.3f}  "
                  f"IQR={sL['iqr']:.3f}  max={sL['mx']:.3f}")
    report.append(f"DRIVEN /scorable across models: median={sY['median']:.3f}  SD={sY['sd']:.3f}  "
                  f"IQR={sY['iqr']:.3f}  max={sY['mx']:.3f}")
    report.append(f"TOP lenient: {tl.pkn} / BIN{tl.binmode} / zeta{tl.zeta:g}  -> "
                  f"{int(tl.Lenient)}/{int(tl.Scorable)} = {tl.lenient_frac:.3f}  "
                  f"({z_l:+.2f} SD above median)")
    report.append(f"TOP driven : {td.pkn} / BIN{td.binmode} / zeta{td.zeta:g}  -> "
                  f"{int(td.driven_pass)}/{int(td.scorable)} = {td.yield_:.3f}  "
                  f"({z_d:+.2f} SD above median)")
    report.append(f"literal 'best > SD across models?'  lenient: {tl.lenient_frac:.3f} > {sL['sd']:.3f} "
                  f"= {tl.lenient_frac>sL['sd']} | driven: {td.yield_:.3f} > {sY['sd']:.3f} "
                  f"= {td.yield_>sY['sd']}")

    # ---- topology + similarity of the two chosen networks ----
    def md(pk,bm):
        r=sel[(sel.pkn==pk)&(sel.binmode==bm)]
        return r.iloc[0].model_dir if len(r) else None
    bL=md(tl.pkn,tl.binmode)+"/solution_connected.bnet"
    bD=md(td.pkn,td.binmode)+"/solution_connected.bnet"
    nL,eL=parse_bnet(bL); nD,eD=parse_bnet(bD)
    euL={(r,t) for r,t,s in eL}; euD={(r,t) for r,t,s in eD}
    report.append(f"\nTOPOLOGY (solution_connected.bnet — inferred connected network, NOT folded):")
    report.append(f"  top-lenient net: {len(nL)} nodes, {len(eL)} signed edges")
    report.append(f"  top-driven  net: {len(nD)} nodes, {len(eD)} signed edges")
    report.append(f"  shared nodes: {len(nL&nD)}  (Jaccard {jac(nL,nD):.3f})")
    report.append(f"  shared edges (unsigned reg->tgt): {len(euL&euD)}  (Jaccard {jac(euL,euD):.3f})")
    report.append(f"  shared edges (signed): {len(eL&eD)}  (Jaccard {jac(eL,eD):.3f})")

    rows.append(dict(cell=cell,
        top_lenient=f"{tl.pkn}/{tl.binmode}/z{tl.zeta:g}",lenient_best=round(tl.lenient_frac,3),
        lenient_median=round(sL['median'],3),lenient_sd=round(sL['sd'],3),lenient_z=round(z_l,2),
        top_driven=f"{td.pkn}/{td.binmode}/z{td.zeta:g}",driven_best=round(td.yield_,3),
        driven_median=round(sY['median'],3),driven_sd=round(sY['sd'],3),driven_z=round(z_d,2),
        nodes_lenient=len(nL),nodes_driven=len(nD),node_jaccard=round(jac(nL,nD),3),
        edge_jaccard_unsigned=round(jac(euL,euD),3),edge_jaccard_signed=round(jac(eL,eD),3)))

print("\n".join(report))
out=pd.DataFrame(rows)
out.to_csv(f"{GN}/models/promising_cross_exp/TOPWINNERS_STATS.tsv",sep="\t",index=False)
print(f"\nwrote {GN}/models/promising_cross_exp/TOPWINNERS_STATS.tsv")
