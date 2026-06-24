import glob,re,ast,pandas as pd,networkx as nx
ROOT="/projects/mending/Raul"; GN=f"{ROOT}/GlomerulusNetwork"
ID=re.compile(r"[A-Za-z_][A-Za-z0-9_.\-]*")
def parse(p):
    G=nx.DiGraph(); act=inh=0
    for ln in open(p):
        ln=ln.strip()
        if "," not in ln or ln.startswith("#"): continue
        t,rule=ln.split(",",1); t=t.strip(); G.add_node(t)
        if rule.strip() in ("0","1"): continue
        for m in ID.finditer(rule):
            x=m.group(0)
            if x in ("and","or","not"): continue
            neg=rule[:m.start()].rstrip().endswith("!"); G.add_edge(x,t); act+=(not neg); inh+=neg
    return G,act,inh
def rd(s):
    try: return list(ast.literal_eval(s).keys())
    except: return []
def metrics(G,res):
    t=pd.read_csv(res,sep="\t"); t=t[t.Status.isin(["PASS","FAIL"])]
    sp=t[t.Strict_Status=="PASS"]; isnil=sp.Expected_Phenotype.astype(str).str.strip().isin(["<nil>","nan",""])
    gc=pd.to_numeric(t.Genes_Correct,errors="coerce").sum(); gt=pd.to_numeric(t.Genes_Total,errors="coerce").sum()
    dp=ddp=0; desc={}
    for _,r in t.iterrows():
        pg=str(r["Perturbation"]).split("=")[0].split(",")[0].strip(); outs=[o for o in rd(r["Readouts"]) if o in G]
        if pg not in G or not outs: continue
        if pg not in desc: desc[pg]=nx.descendants(G,pg)
        if any(o in desc[pg] for o in outs):
            dp+=1; ddp+=(r["Status"]=="PASS")
    return dict(scor=len(t),lenient=int((t.Status=="PASS").sum()),strict=len(sp),
                specific=int((~isnil).sum()),nil=int(isnil.sum()),gene=round(gc/gt,2),
                directed=dp,driven=ddp)
B="Sweep_Podocyte/signfix_matrix"
def g1(pat): return glob.glob(pat)[0]
MODELS=[
 ("carried (combatseq z0.025)", g1(f"{B}/pod_combatseq_spearman_perexp_FDR005_BINcombatseq/*bin0.025_*/solution_connected.bnet"), "validation/connected/folded/res_maboss.tsv"),
 ("top lenient: P3 uq z0.02",   g1(f"{B}/pod_uqcombat_spearman_perexp_FDR005_BINuq/*bin0.02_*/zval_maboss/network_connected.bnet"), "zval_maboss/res.tsv"),
 ("pipeline driven: V uq z0.045",g1(f"{B}/pod_uqcombat_pearson_pooled_FDR005_BINuq/*bin0.045_*/zval_maboss/network_connected.bnet"), "zval_maboss/res.tsv"),
 ("driven anywhere: uqc-Spear-FDR001 raw z0.02", g1(f"{B}/pod_uqcombat_spearman_perexp_FDR001_BINraw/*bin0.02_*/solution_connected.bnet"), "validation/connected/folded/res_maboss.tsv"),
]
rows=[]
for lab,net,resrel in MODELS:
    G,act,inh=parse(net)
    md=net.split("/zval_maboss")[0].split("/solution_connected")[0]
    res=net.replace("network_connected.bnet","res.tsv") if "zval_maboss" in net else f"{md}/{resrel}"
    m=metrics(G,res); wcc=list(nx.weakly_connected_components(G))
    rows.append(dict(model=lab,nodes=G.number_of_nodes(),edges=G.number_of_edges(),comps=len(wcc),
                     giant=max(len(c) for c in wcc),inh_pct=round(100*inh/(act+inh)),**m))
df=pd.DataFrame(rows)
df.to_csv(f"{GN}/models/promising_cross_exp/CANDIDATE_COMPARISON.tsv",sep="\t",index=False); print(df[["model","nodes","edges","comps","giant","inh_pct","scor","lenient","strict","specific","nil","gene","directed","driven"]].to_string(index=False))
