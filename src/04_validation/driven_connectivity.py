#!/usr/bin/env python3
"""For every all-zeta validated model: how many validation experiments have the perturbed gene
connected to its readout in the inferred network, and how many of those PASS.
  same-component : perturbed gene and >=1 readout in the same weakly-connected component
  directed-path  : >=1 readout reachable from the perturbed gene by a directed path (can be driven)
  driven-pass    : directed-path AND the experiment passes (genuine perturbation-driven validation)
Reads each model's zval_maboss/network_connected.bnet + zval_maboss/res.tsv (built by validate_all_zeta).
"""
import glob, re, ast
import networkx as nx, pandas as pd
ROOT="/projects/mending/Raul"
COMBOS={"POD":("Sweep_Podocyte",[("raw_spearman_perexp_FDR005","raw","P1"),("combatseq_spearman_perexp_FDR005","combatseq","P2"),
        ("uqcombat_spearman_perexp_FDR005","uq","P3"),("uqcombat_pearson_pooled_FDR005","uq","V"),
        ("uqcombat_spearman_perexp_FDR005","raw","rawbin_UQperexp")]),
 "PEC":("Sweep_PEC",[("raw_spearman_perexp_FDR005","raw","P1"),("combatseq_spearman_perexp_FDR005","combatseq","P2"),
        ("uqcombat_spearman_perexp_FDR005","uq","P3"),("uqcombat_pearson_pooled_FDR005","uq","V"),
        ("uqcombat_spearman_perexp_FDR005","raw","rawbin_UQperexp")])}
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
            if t in ("and","or","not"): continue
            G.add_edge(t,tgt)
    return G
def readouts(s):
    try: return list(ast.literal_eval(s).keys())
    except: return []
rows=[]
for cell,(root,combos) in COMBOS.items():
    for pkn,bm,lab in combos:
        for res in glob.glob(f"{root}/signfix_matrix/{cell.lower()}_{pkn}_BIN{bm}/*/zval_maboss/res.tsv"):
            z=float(re.search(r'_bin([0-9.]+)_maxcl',res).group(1))
            bnet=res.replace("res.tsv","network_connected.bnet")
            try: G=parse(bnet)
            except: continue
            wcc={n:i for i,c in enumerate(nx.weakly_connected_components(G)) for n in c}
            desc_cache={}
            t=pd.read_csv(res,sep="\t"); t=t[t.Status.isin(["PASS","FAIL"])]
            n_wcc=n_reach=n_reach_pass=0
            for _,r in t.iterrows():
                pg=str(r["Perturbation"]).split("=")[0].split(",")[0].strip()
                outs=[o for o in readouts(r["Readouts"]) if o in G]
                if pg not in G or not outs: continue
                if any(wcc.get(o)==wcc.get(pg) for o in outs): n_wcc+=1
                if pg not in desc_cache: desc_cache[pg]=nx.descendants(G,pg)
                reach=any(o in desc_cache[pg] for o in outs)
                if reach:
                    n_reach+=1
                    if r["Status"]=="PASS": n_reach_pass+=1
            rows.append(dict(cell=cell,pipeline=lab,binmode=bm,zeta=z,scorable=len(t),
                             same_comp=n_wcc,directed_path=n_reach,driven_pass=n_reach_pass))
df=pd.DataFrame(rows)
for cell in ["POD","PEC"]:
    d=df[df.cell==cell].sort_values(["driven_pass","directed_path"],ascending=False)
    print(f"\n===== {cell}: ranked by driven-pass (directed pert->readout AND passes) =====")
    print(d[["pipeline","binmode","zeta","scorable","same_comp","directed_path","driven_pass"]].head(8).to_string(index=False))
df.to_csv(f"{ROOT}/GlomerulusNetwork/models/promising_cross_exp/DRIVEN_CONNECTIVITY.tsv",sep="\t",index=False)
print("\nwrote DRIVEN_CONNECTIVITY.tsv")
