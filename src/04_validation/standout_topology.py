#!/usr/bin/env python3
"""Topology of the all-zeta standout models vs the carried models, from their reconnected networks
(zval_maboss/network_connected.bnet, produced during the all-zeta validation)."""
import glob, re
import networkx as nx
ROOT="/projects/mending/Raul"
MODELS=[
 ("POD P3 uq z0.02 (top lenient)","Sweep_Podocyte","pod_uqcombat_spearman_perexp_FDR005_BINuq","0.02"),
 ("POD P1 raw z0.015 (genuine)","Sweep_Podocyte","pod_raw_spearman_perexp_FDR005_BINraw","0.015"),
 ("POD carried combatseq z0.02","Sweep_Podocyte","pod_combatseq_spearman_perexp_FDR005_BINcombatseq","0.02"),
 ("PEC P1 raw z0.01 (top genuine)","Sweep_PEC","pec_raw_spearman_perexp_FDR005_BINraw","0.01"),
 ("PEC carried raw z0.015","Sweep_PEC","pec_raw_spearman_perexp_FDR005_BINraw","0.015"),
]
ID=re.compile(r"[A-Za-z_][A-Za-z0-9_.\-]*")
def parse_bnet(path):
    G=nx.DiGraph(); act=inh=0
    for ln in open(path):
        ln=ln.strip()
        if not ln or ln.startswith("#") or "," not in ln: continue
        tgt,rule=ln.split(",",1); tgt=tgt.strip()
        G.add_node(tgt)
        if rule.strip() in ("0","1"): continue
        # tokenize regulators with sign (preceded by ! / not)
        for m in ID.finditer(rule):
            tok=m.group(0)
            if tok in ("and","or","not"): continue
            pre=rule[:m.start()]
            neg = pre.rstrip().endswith("!") or re.search(r"\bnot\s*$",pre) is not None
            G.add_edge(tok,tgt,sign=-1 if neg else 1)
            if neg: inh+=1
            else: act+=1
    return G,act,inh
print(f"{'model':34} {'nodes':>6} {'edges':>6} {'WCC':>5} {'giant':>6} {'act/inh':>10} {'top hubs (by degree)'}")
for lab,root,stem,z in MODELS:
    g=glob.glob(f"{ROOT}/{root}/signfix_matrix/{stem}/*bin{z}_*/zval_maboss/network_connected.bnet")
    if not g: print(f"{lab:34} (no network_connected.bnet)"); continue
    G,act,inh=parse_bnet(g[0])
    wccs=list(nx.weakly_connected_components(G)); giant=max((len(c) for c in wccs),default=0)
    deg=sorted(G.degree,key=lambda x:-x[1])[:5]
    hubs=", ".join(f"{n}({d})" for n,d in deg)
    print(f"{lab:34} {G.number_of_nodes():>6} {G.number_of_edges():>6} {len(wccs):>5} {giant:>6} {f'{act}/{inh}':>10}  {hubs}")
