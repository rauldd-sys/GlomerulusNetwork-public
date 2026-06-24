#!/usr/bin/env python3
"""Two figures for the lenient vs driven winners.

FIG 1  fig_winners_scatter.png
  Per cell: scatter of ALL solved models (connected/folded/MaBoSS),
  x = lenient/scorable, y = driven_pass/scorable. Marker size = #edges,
  colour = binmode (topology context). Median crosshair + +-1SD band.
  Gold star = top lenient model, red star = top driven model.

FIG 2  fig_winners_netcompare.png
  Per cell: node Venn + unsigned-edge Venn of the top-lenient vs top-driven
  connected/folded networks, a topology stats table, and the shared-core
  subnetwork (shared nodes + shared edges) drawn with networkx.

TOPOLOGY (node/edge counts, Jaccard, drawings) = <model_dir>/solution_connected.bnet
(the inferred connected network; NEVER the folded conn_folded.bnet). Validation METRICS
(lenient/driven pass) come from the connected/folded MaBoSS run, which is how they were scored.
zeta per model = highest solvable zeta (select_signfix_solutions.py), NOT tuned to
the metric -> annotated on every star.
"""
import re, numpy as np, pandas as pd, networkx as nx
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib_venn import venn2

GN="/projects/mending/Raul/GlomerulusNetwork"; OUT=f"{GN}/figures"
VS={"POD":"/projects/mending/Raul/Sweep_Podocyte/signfix_matrix/VALIDATION_SUMMARY_pod.tsv",
    "PEC":"/projects/mending/Raul/Sweep_PEC/signfix_matrix/VALIDATION_SUMMARY_pec.tsv"}
SEL={"POD":"/projects/mending/Raul/Sweep_Podocyte/signfix_matrix/SELECTED_pod.tsv",
     "PEC":"/projects/mending/Raul/Sweep_PEC/signfix_matrix/SELECTED_pec.tsv"}
ds=pd.read_csv(f"{GN}/models/promising_cross_exp/DRIVEN_SCORE.tsv",sep="\t")
BINS=["raw","combatseq","uq","uqcombat","uqlog"]
BCOL=dict(zip(BINS,["#4477AA","#EE6677","#228833","#CCBB44","#AA3377"]))

def parse_bnet(path):
    nodes=set(); edges=set()
    try: lines=open(path).read().splitlines()
    except FileNotFoundError: return nodes,edges
    for ln in lines:
        ln=ln.strip()
        if not ln or ln.startswith("#") or "," not in ln or ln.lower().startswith("targets"): continue
        tgt,rhs=ln.split(",",1); tgt=tgt.strip(); nodes.add(tgt)
        for neg,reg in re.findall(r"(!?)\s*([A-Za-z_]\w*)",rhs):
            if reg in ("0","1"): continue
            nodes.add(reg); edges.add((reg,tgt,"-" if neg=="!" else "+"))
    return nodes,edges

def jac(a,b): return len(a&b)/len(a|b) if (a|b) else 0.0

def build(cell):
    v=pd.read_csv(VS[cell],sep="\t")
    v=v[(v.variant=="connected")&(v.fold=="folded")&(v.engine=="maboss")].copy()
    v["lenient_frac"]=v.Lenient/v.Scorable
    d=ds[ds.cell==cell][["pkn","binmode","zeta","scorable","driven_pass","yield_"]]
    sel=pd.read_csv(SEL[cell],sep="\t")[["pkn","binmode","model_dir"]]
    m=v.merge(d,on=["pkn","binmode"],how="inner",suffixes=("","_d")).merge(sel,on=["pkn","binmode"],how="left")
    n_e=[]
    for _,r in m.iterrows():
        nodes,edges=parse_bnet(f"{r.model_dir}/solution_connected.bnet")
        n_e.append((len(nodes),len(edges)))
    m["nodes"],m["edges"]=zip(*n_e)
    return m

# ---------------- FIG 1: scatter ----------------
fig,axs=plt.subplots(1,2,figsize=(15,6.2),sharex=True,sharey=True)  # common lenient(x) & driven(y) axes
DAT={}
for k,cell in enumerate(["POD","PEC"]):
    m=build(cell); DAT[cell]=m; ax=axs[k]
    rng=np.random.RandomState(0)
    jit=(rng.rand(len(m))-0.5)*0.004     # tiny y-jitter to separate the driven=0 pile
    for bm in BINS:
        s=m[m.binmode==bm]
        ax.scatter(s.lenient_frac, s.yield_+jit[m.binmode.values==bm], s=np.clip(s.edges/4,15,300),
                   c=BCOL[bm], alpha=0.55, edgecolors="k", linewidths=0.3, label=bm)
    mlx,slx=m.lenient_frac.median(),m.lenient_frac.std(ddof=1)
    mdy,sdy=m.yield_.median(),m.yield_.std(ddof=1)
    ax.axvline(mlx,color="grey",ls="--",lw=0.8); ax.axhline(mdy,color="grey",ls="--",lw=0.8)
    ax.axvspan(mlx-slx,mlx+slx,color="grey",alpha=0.07); ax.axhspan(mdy-sdy,mdy+sdy,color="grey",alpha=0.07)
    tl=m.sort_values("lenient_frac",ascending=False).iloc[0]
    td=m.sort_values("yield_",ascending=False).iloc[0]
    ax.scatter([tl.lenient_frac],[tl.yield_],marker="*",s=620,c="gold",edgecolors="k",linewidths=1.1,zorder=5)
    ax.scatter([td.lenient_frac],[td.yield_],marker="*",s=620,c="red",edgecolors="k",linewidths=1.1,zorder=5)
    arr=dict(arrowstyle="-",color="grey",lw=0.6)
    ax.annotate(f"top lenient\n{tl.pkn}\n{tl.binmode} ζ{tl.zeta:g}  {int(tl.Lenient)}/{int(tl.Scorable)}",
                (tl.lenient_frac,tl.yield_),textcoords="offset points",xytext=(-12,-46),fontsize=6.5,
                ha="right",color="#806000",arrowprops=arr)
    ax.annotate(f"top driven\n{td.pkn}\n{td.binmode} ζ{td.zeta:g}  {int(td.driven_pass)}/{int(td.scorable)}",
                (td.lenient_frac,td.yield_),textcoords="offset points",xytext=(12,-46),fontsize=6.5,
                ha="left",color="#aa0000",arrowprops=arr)
    ax.set_xlabel("lenient / scorable  (perturbation-independent pass)")
    ax.set_ylabel("driven_pass / scorable  (perturbation-driven pass)")
    ax.set_title(f"{cell} — all {len(m)} models (connected/folded/MaBoSS)\n"
                 f"lenient med={mlx:.2f}±{slx:.2f}  ·  driven med={mdy:.2f}±{sdy:.2f}")
leg=[Line2D([0],[0],marker='o',color='w',markerfacecolor=BCOL[b],markeredgecolor='k',label=b,markersize=8) for b in BINS]
leg+=[Line2D([0],[0],marker='*',color='w',markerfacecolor='gold',markeredgecolor='k',label='top lenient',markersize=15),
      Line2D([0],[0],marker='*',color='w',markerfacecolor='red',markeredgecolor='k',label='top driven',markersize=15)]
axs[1].legend(handles=leg,title="binmode (size∝#edges)",fontsize=7,loc="upper right")
fig.suptitle("Validation vs topology — driven-pass collapses to ~0 even where lenient-pass is high "
             "(y jittered ±0.002 for visibility)",fontsize=11)
fig.tight_layout(); fig.savefig(f"{OUT}/fig_winners_scatter.png",dpi=200); plt.close(fig)
print("wrote fig_winners_scatter.png")

# ---------------- FIG 2: network comparison ----------------
fig=plt.figure(figsize=(15,9)); gs=fig.add_gridspec(2,3,width_ratios=[1,1,1.4])
for k,cell in enumerate(["POD","PEC"]):
    m=DAT[cell]
    tl=m.sort_values("lenient_frac",ascending=False).iloc[0]
    td=m.sort_values("yield_",ascending=False).iloc[0]
    nL,eL=parse_bnet(f"{tl.model_dir}/solution_connected.bnet")
    nD,eD=parse_bnet(f"{td.model_dir}/solution_connected.bnet")
    euL={(r,t) for r,t,s in eL}; euD={(r,t) for r,t,s in eD}
    # node venn
    axn=fig.add_subplot(gs[k,0])
    venn2([nL,nD],("top-lenient","top-driven"),set_colors=("gold","red"),alpha=0.5,ax=axn)
    axn.set_title(f"{cell} — NODES  (Jaccard {jac(nL,nD):.3f})",fontsize=9)
    # edge venn (unsigned)
    axe=fig.add_subplot(gs[k,1])
    venn2([euL,euD],("top-lenient","top-driven"),set_colors=("gold","red"),alpha=0.5,ax=axe)
    axe.set_title(f"{cell} — EDGES unsigned  (Jaccard {jac(euL,euD):.3f})",fontsize=9)
    # shared-core subnetwork
    axg=fig.add_subplot(gs[k,2]); shared=nL&nD; se=euL&euD
    G=nx.DiGraph(); G.add_nodes_from(shared); G.add_edges_from(se)
    G.remove_nodes_from([n for n in list(G) if G.degree(n)==0])
    if len(G):
        pos=nx.spring_layout(G,seed=1,k=0.6)
        nx.draw_networkx_edges(G,pos,ax=axg,edge_color="#555",arrows=True,arrowsize=6,width=0.7)
        nx.draw_networkx_nodes(G,pos,ax=axg,node_size=120,node_color="#7fbf7b",edgecolors="k",linewidths=0.4)
        nx.draw_networkx_labels(G,pos,ax=axg,font_size=5.5)
    inhL=100*sum(1 for *_,s in eL if s=='-')/max(len(eL),1)
    inhD=100*sum(1 for *_,s in eD if s=='-')/max(len(eD),1)
    axg.set_title(f"{cell} — shared core ({G.number_of_nodes()}n/{G.number_of_edges()}e)\n"
                  f"lenient net {len(nL)}n {len(eL)}e inh{inhL:.0f}%  |  driven net {len(nD)}n {len(eD)}e inh{inhD:.0f}%",
                  fontsize=8)
    axg.axis("off")
fig.suptitle("Top-lenient vs top-driven networks (solution_connected.bnet) are largely disjoint "
             "— 'best' depends on the metric",fontsize=11)
fig.tight_layout(); fig.savefig(f"{OUT}/fig_winners_netcompare.png",dpi=200); plt.close(fig)
print("wrote fig_winners_netcompare.png")
