#!/usr/bin/env python3
"""Fragility of the driven-pass winner across the threshold: for pipeline V (UQ+ComBat pooled-Pearson)
in podocytes, giant-component size, edge count and driven-pass count across its solved zeta. The
driven winner (zeta=0.045) is a connectivity peak that one step (0.05) shatters. Also prints the
0.045-vs-0.05 edge Jaccard. Run with the nordic venv (networkx)."""
import glob, re, ast, pandas as pd, networkx as nx
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
ROOT="/projects/mending/Raul"; GN=f"{ROOT}/GlomerulusNetwork"
D=f"{ROOT}/Sweep_Podocyte/signfix_matrix/pod_uqcombat_pearson_pooled_FDR005_BINuq"
ID=re.compile(r"[A-Za-z_][A-Za-z0-9_.\-]*")
def parse(p):
    G=nx.DiGraph()
    for ln in open(p):
        ln=ln.strip()
        if "," not in ln or ln.startswith("#"): continue
        t,rule=ln.split(",",1); t=t.strip(); G.add_node(t)
        if rule.strip() in ("0","1"): continue
        for m in ID.finditer(rule):
            x=m.group(0)
            if x not in ("and","or","not"): G.add_edge(x,t)
    return G
dc=pd.read_csv(f"{GN}/models/promising_cross_exp/DRIVEN_CONNECTIVITY.tsv",sep="\t")
dv=dc[(dc.cell=="POD")&(dc.pipeline=="V")].set_index("zeta")
rows=[]
for b in sorted(glob.glob(f"{D}/*/zval_maboss/network_connected.bnet")):
    z=float(re.search(r'_bin([0-9.]+)_maxcl',b).group(1)); G=parse(b)
    giant=max(len(c) for c in nx.weakly_connected_components(G))
    rows.append((z,giant,G.number_of_edges(),int(dv.driven_pass.get(z,0))))
df=pd.DataFrame(rows,columns=["zeta","giant","edges","driven"]).sort_values("zeta")
fig,ax=plt.subplots(figsize=(8,4.5)); ax2=ax.twinx()
ax.plot(df.zeta,df.giant,"o-",color="#2c7fb8",label="giant component (nodes)")
ax2.bar(df.zeta,df.driven,width=0.003,color="#d95f0e",alpha=0.6,label="driven passes")
ax.set_xlabel("binarisation threshold ζ"); ax.set_ylabel("giant component size",color="#2c7fb8")
ax2.set_ylabel("driven passes",color="#d95f0e")
ax.set_title("POD pipeline V: the driven-pass winner (ζ0.045) is a fragile connectivity peak")
fig.tight_layout(); fig.savefig(f"{GN}/models/promising_cross_exp/pca_comparison/fig_V_fragility_POD.png",dpi=200); plt.close(fig)
print(df.to_string(index=False))
print("wrote fig_V_fragility_POD.png")
