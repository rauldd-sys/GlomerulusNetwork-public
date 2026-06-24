#!/usr/bin/env python
"""Condense per-cluster g:Profiler ORA output (enrichment_per_cluster.json) into
a compact, report-ready Markdown table: top GO:BP terms per cluster plus the
best KEGG/Reactome pathway, FDR-annotated.  Writes one combined doc for both
promising networks.
"""
import os
import json

RUNS = [
    ("Podocyte (ComBat-seq, FDR005, bin0.02)",
     "models/promising_runs/Podocyte_combatseq_FDR005_bin0.02"),
    ("PEC (raw per-exp, FDR005)",
     "models/promising_runs/PEC_raw_FDR005"),
]
TOP_BP = 6          # top GO:BP terms shown per cluster
EXTRA = 2           # extra pathway terms (KEGG/REAC) shown per cluster
OUT = "docs/go_enrichment_per_cluster.md"


def fmt_fdr(p):
    return f"{p:.1e}"


def cluster_block(rows_for_cluster):
    bp = [r for r in rows_for_cluster if r["source"] == "GO:BP"][:TOP_BP]
    paths = [r for r in rows_for_cluster if r["source"] in ("KEGG", "REAC")][:EXTRA]
    lines = []
    for r in bp:
        flag = "**" if r["sig_strict"] else ""
        lines.append(f"| {flag}{r['term_name']}{flag} | {r['source']} | {fmt_fdr(r['FDR'])} "
                     f"| {r['intersection_size']}/{r['term_size']} |")
    for r in paths:
        flag = "**" if r["sig_strict"] else ""
        lines.append(f"| {flag}{r['term_name']}{flag} | {r['source']} | {fmt_fdr(r['FDR'])} "
                     f"| {r['intersection_size']}/{r['term_size']} |")
    return lines


def main():
    doc = []
    doc.append("# GO / pathway over-representation per connected cluster\n")
    doc.append("**Method (RECeSS recommendations).** Over-representation analysis (ORA) "
               "via g:Profiler (g:GOSt), organism *hsapiens*. **Clusters** = weakly-connected "
               "components of the inferred regulatory graph (`solution_connected.bnet`) with "
               "≥ 10 genes. **Background** = `GENESET.txt`, i.e. the genes NORDic considered "
               "as candidate network nodes (the measured / prior-network universe) — the whole "
               "genome is deliberately NOT used as background. **Sources** = GO:BP/MF/CC, KEGG, "
               "Reactome. **Correction** = Benjamini-Hochberg FDR; terms with FDR < 0.20 are listed, "
               "**bold** marks FDR < 0.05.\n")

    for title, run in RUNS:
        jpath = os.path.join(run, "go_enrichment", "enrichment_per_cluster.json")
        cpath = os.path.join(run, "go_enrichment", "clusters.tsv")
        rows = json.load(open(jpath))
        # cluster meta (size + hubs) from clusters.tsv, preserve order
        meta = {}
        order = []
        for ln in open(cpath).read().splitlines()[1:]:
            cid, size, hubs, _genes = ln.split("\t")
            meta[cid] = (int(size), hubs)
            order.append(cid)
        by_cluster = {}
        for r in rows:
            by_cluster.setdefault(r["cluster"], []).append(r)
        for v in by_cluster.values():
            v.sort(key=lambda r: r["FDR"])

        doc.append(f"\n## {title}\n")
        nclusters = len(order)
        doc.append(f"Network: {nclusters} connected clusters ≥ 10 genes.\n")
        for cid in order:
            size, hubs = meta[cid]
            if cid not in by_cluster:
                doc.append(f"\n### {cid}  (n={size}; hubs: {hubs})\n_No term passed FDR < 0.20._\n")
                continue
            doc.append(f"\n### {cid}  (n={size}; hubs: {hubs})\n")
            doc.append("| Term | Source | FDR | overlap |")
            doc.append("|---|---|---|---|")
            doc.extend(cluster_block(by_cluster[cid]))

    open(OUT, "w").write("\n".join(doc) + "\n")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
