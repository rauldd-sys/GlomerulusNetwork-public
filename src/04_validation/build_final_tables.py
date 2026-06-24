#!/usr/bin/env python
"""build_final_tables.py — Final per-cell validation tables (connected basis).

For every connected solution we've tested, computes the full stat row
(Scorable, Lenient, Strict, Specific, Nil, Genes, Gene%, Skipped, Testable,
Test.passed) on the CONNECTED network, expanded validation set, MaBoSS 10000,
and writes one file per cell line (POD_FINAL_TABLE / PEC_FINAL_TABLE, .tsv + .md).

Testable = experiments where the perturbation shares a connected component with
>=1 readout (i.e. the perturbation can actually reach a measured gene).
Test.passed = of those, how many pass strictly (P(expected) >= 0.5).
"""
import ast, os, csv
from collections import defaultdict
import pandas as pd
import mpbn

ROOT = "/projects/mending/Raul/GlomerulusNetwork"
VPOD = f"{ROOT}/data/podocyte_data/validation_data/Pert_genes_val_expanded.tsv"
VPEC = f"{ROOT}/data/pec_data/validation_data/Pert_genes_val_PEC_expanded.tsv"
PR = f"{ROOT}/models/promising_runs"
RES = f"{ROOT}/src/04_validation/results"

# (label, connected_bnet, connected_res_tsv, validation_tsv)
POD = [
 ("raw bin0.01", f"{PR}/Podocyte_raw_FDR005/solution_connected.bnet", f"{RES}/binsweep/POD_raw_bin0.01_CONN_res.tsv", VPOD),
 ("combatseq bin0.01", f"{PR}/Podocyte_combatseq_FDR005/solution_connected.bnet", f"{RES}/expanded/Podocyte_combatseq_expanded_res.tsv", VPOD),
 ("combatseq bin0.02", f"{PR}/Podocyte_combatseq_FDR005_bin0.02/solution_connected.bnet", f"{RES}/binsweep/POD_combatseq_bin0.02_CONN_res.tsv", VPOD),
 ("pooled-Pearson bin0.02", f"{PR}/POD_uqcombat_pooled_pearson_FDR005_bin0.02/solution_connected.bnet", f"{RES}/uqcombat_pod/uqpod_CONN_res.tsv", VPOD),
 ("pooled-Pearson bin0.05", f"{PR}/POD_uqcombat_pooled_pearson_FDR005_bin0.05/solution_connected.bnet", f"{RES}/uqcombat_pod_b05/CONN_res.tsv", VPOD),
 ("raw+UQpooledPearson bin0.02", f"{PR}/POD_raw_uqpooledpearson_FDR005_bin0.02/solution_connected.bnet", f"{RES}/uqcombat_pod_raw_b02/CONN_res.tsv", VPOD),
 ("combatseq+UQpooledPearson bin0.04", f"{PR}/POD_combatseq_uqpooledpearson_FDR005_bin0.04/solution_connected.bnet", f"{RES}/uqcombat_pod_combat_b04/CONN_res.tsv", VPOD),
]
PEC = [
 ("raw bin0.01", f"{PR}/PEC_raw_FDR005/solution_connected.bnet", f"{RES}/expanded/PEC_raw_FDR005_expanded_res.tsv", VPEC),
 ("UQ per-exp Pearson bin0.03", f"{PR}/PEC_uqcombat_pearson_FDR005_bin0.03/solution_connected.bnet", f"{RES}/uqcombat/uq_CONN_res.tsv", VPEC),
 ("UQ pooled Pearson bin0.03", f"{PR}/PEC_uqcombat_pooled_pearson_FDR005_bin0.03/solution_connected.bnet", f"{RES}/uqcombat_pooled/uqp_CONN_res.tsv", VPEC),
 ("rawperexp+UQpooledPearson bin0.05", f"{PR}/PEC_rawperexp_uqpooledpearson_FDR005_bin0.05/solution_connected.bnet", f"{RES}/uqcombat_pec_rpe_b05/CONN_res.tsv", VPEC),
]

def components(bnet):
    bn = mpbn.load(bnet); nodes = set(bn); parent = {g: g for g in nodes}
    def f(x):
        while parent[x] != x: parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for g in bn:
        for r in bn[g].symbols:
            r = str(r)
            if r in parent: parent[f(r)] = f(g)
    grp = defaultdict(list)
    for g in nodes: grp[f(g)].append(g)
    g2c = {}
    for i, c in enumerate(sorted(grp.values(), key=len, reverse=True)):
        for g in c: g2c[g] = i
    return nodes, g2c

def row(label, bnet, res_tsv, vtsv):
    if not (os.path.exists(bnet) and os.path.exists(res_tsv)):
        return [label, "maboss"] + ["NA"] * 10
    t = pd.read_csv(res_tsv, sep="\t")
    scor = t[t.Status.isin(["PASS", "FAIL"])]; skip = t[~t.Status.isin(["PASS", "FAIL"])]
    sp = scor[scor.Strict_Status == "PASS"]
    isnil = sp.Expected_Phenotype.astype(str).str.strip().isin(["<nil>", "nan", ""])
    gc = pd.to_numeric(scor.Genes_Correct, errors="coerce").sum()
    gt = pd.to_numeric(scor.Genes_Total, errors="coerce").sum()
    nodes, g2c = components(bnet); df = pd.read_csv(vtsv, sep="\t"); res = t.set_index("Exp")
    ntest = tpass = 0
    for exp, r in df.iterrows():
        pin = [g for g in ast.literal_eval(r.Perturbed) if g in nodes]
        rin = [g for g in ast.literal_eval(r.Readouts) if g in nodes]
        if not (pin and rin): continue
        pc = {g2c[g] for g in pin}
        if not any(g2c[g] in pc for g in rin): continue
        ntest += 1
        if exp in res.index and res.loc[exp].Strict_Status == "PASS": tpass += 1
    return [label, "maboss", len(scor), int((scor.Status == "PASS").sum()), len(sp),
            int((~isnil).sum()), int(isnil.sum()), f"{gc:.0f}/{gt:.0f}",
            f"{100*gc/gt:.0f}%" if gt else "-", len(skip), ntest, tpass]

HDR = ["Model", "Eng", "Scorable", "Lenient", "Strict", "Specific", "Nil",
       "Genes", "Gene%", "Skipped", "Testable", "Test.passed"]

def build(models, cell):
    rows = [row(*m) for m in models]
    # rank by Testable desc, then Test.passed desc (numeric rows only)
    rows.sort(key=lambda r: (-(r[10] if isinstance(r[10], int) else -1),
                             -(r[11] if isinstance(r[11], int) else -1)))
    out = f"{RES}/{cell}_FINAL_TABLE"
    with open(out + ".tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t"); w.writerow(HDR); w.writerows(rows)
    md = ["| " + " | ".join(HDR) + " |", "|" + "|".join(["---"] * len(HDR)) + "|"]
    md += ["| " + " | ".join(str(x) for x in r) + " |" for r in rows]
    open(out + ".md", "w").write(f"# {cell} validation — all connected solutions "
                                 f"(expanded set, MaBoSS 10000)\n\n" + "\n".join(md) + "\n")
    print(f"\n=== {cell} (connected basis) ===")
    print("\n".join(md))
    print(f"saved {out}.tsv / .md")

if __name__ == "__main__":
    build(POD, "POD")
    build(PEC, "PEC")
