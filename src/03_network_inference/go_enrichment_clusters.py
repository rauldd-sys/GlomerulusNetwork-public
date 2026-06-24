#!/usr/bin/env python
"""GO / pathway over-representation analysis (ORA) per connected cluster of an
inferred Boolean network (NORDic ``solution_connected.bnet``).

Methodology (follows RECeSS pathway-enrichment recommendations,
https://recess-eu-project.github.io/flash%20lecture/pathway-enrichment-1/):

  * Method  : over-representation analysis (ORA), one query per cluster.
  * Cluster : weakly-connected component of the inferred regulatory graph
              with >= MIN_CLUSTER genes (smaller ones lack ORA power).
  * Universe: GENESET.txt = the genes NORDic considered as candidate nodes
              (the measured / prior-network universe).  We DO NOT use the
              whole genome as background (explicitly advised against).
  * Sources : GO:BP, GO:MF, GO:CC, KEGG, Reactome.
  * Correction: FDR (Benjamini-Hochberg) via g:Profiler; we keep FDR < 0.05
              and additionally flag the laxer FDR < 0.20 acceptable threshold.
  * Engine  : g:Profiler g:GOSt REST API (supports a custom background, which
              Enrichr does not) -- organism hsapiens (symbols are human /
              human-ortholog mapped).

Usage:
    python go_enrichment_clusters.py <run_folder> [min_cluster_size]
"""
import os
import re
import sys
import time
import json
import requests
import networkx as nx

GP_URL = "https://biit.cs.ut.ee/gprofiler/api/gost/profile/"
SOURCES = ["GO:BP", "GO:MF", "GO:CC", "KEGG", "REAC"]
MIN_CLUSTER = 10
FDR_STRICT = 0.05
FDR_LAX = 0.20


def parse_bnet(path):
    """target, boolean_function  ->  directed graph (regulator -> target)."""
    G = nx.DiGraph()
    tok = re.compile(r"[A-Za-z_][A-Za-z0-9_.\-]*")
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or "," not in line:
                continue
            tgt, fx = line.split(",", 1)
            tgt = tgt.strip()
            G.add_node(tgt)
            for m in tok.findall(fx.strip()):
                if m in ("0", "1"):
                    continue
                G.add_edge(m, tgt)
    return G


def clusters_from_graph(G, min_size):
    """Weakly-connected components >= min_size, ranked largest-first."""
    comps = sorted(nx.weakly_connected_components(G), key=len, reverse=True)
    out = []
    deg = dict(G.degree())  # total (in+out) degree for hub annotation
    for i, c in enumerate(comps, 1):
        if len(c) < min_size:
            continue
        hubs = sorted(c, key=lambda g: deg.get(g, 0), reverse=True)[:5]
        out.append((f"C{i:02d}", sorted(c), hubs))
    return out


def gprofiler_ora(genes, background, query_name="q"):
    payload = {
        "organism": "hsapiens",
        "query": {query_name: list(genes)},
        "sources": SOURCES,
        "user_threshold": FDR_LAX,            # keep terms up to lax FDR, flag strict later
        "significance_threshold_method": "fdr",
        "background": list(background),
        "domain_scope": "custom_annotated",
        "no_iea": False,
        "ordered": False,
        "all_results": False,
    }
    for attempt in range(4):
        try:
            r = requests.post(GP_URL, json=payload, timeout=120,
                              headers={"User-Agent": "GlomerulusNetwork-ORA"})
            r.raise_for_status()
            return r.json().get("result", [])
        except Exception as e:  # noqa: BLE001
            if attempt == 3:
                print(f"    !! g:Profiler failed for {query_name}: {e}")
                return []
            time.sleep(3 * (attempt + 1))
    return []


def main():
    run = sys.argv[1].rstrip("/")
    min_size = int(sys.argv[2]) if len(sys.argv) > 2 else MIN_CLUSTER
    net = os.path.join(run, "solution_connected.bnet")
    gs = os.path.join(run, "GENESET.txt")
    outdir = os.path.join(run, "go_enrichment")
    os.makedirs(outdir, exist_ok=True)

    G = parse_bnet(net)
    background = sorted(set(l.strip() for l in open(gs) if l.strip()) | set(G.nodes()))
    clusters = clusters_from_graph(G, min_size)
    label = os.path.basename(run)
    print(f"\n=== {label} ===")
    print(f"graph: {G.number_of_nodes()} nodes / {G.number_of_edges()} edges | "
          f"background={len(background)} | clusters>= {min_size}: {len(clusters)}")

    # cluster membership table
    with open(os.path.join(outdir, "clusters.tsv"), "w") as fh:
        fh.write("cluster\tsize\thub_genes\tgenes\n")
        for cid, genes, hubs in clusters:
            fh.write(f"{cid}\t{len(genes)}\t{','.join(hubs)}\t{','.join(genes)}\n")

    rows = []
    for cid, genes, hubs in clusters:
        res = gprofiler_ora(genes, background, cid)
        res = [t for t in res if t.get("p_value", 1) <= FDR_LAX]
        res.sort(key=lambda t: t.get("p_value", 1))
        nstrict = sum(1 for t in res if t["p_value"] < FDR_STRICT)
        print(f"  {cid} (n={len(genes):3d}, hubs={','.join(hubs[:3])}): "
              f"{len(res):3d} terms FDR<{FDR_LAX}, {nstrict} FDR<{FDR_STRICT}")
        for t in res:
            rows.append({
                "cluster": cid, "cluster_size": len(genes),
                "hub_genes": ",".join(hubs),
                "source": t["source"], "term_id": t["native"], "term_name": t["name"],
                "FDR": t["p_value"], "term_size": t["term_size"],
                "query_size": t["query_size"], "intersection_size": t["intersection_size"],
                "precision": round(t.get("precision", 0), 4),
                "recall": round(t.get("recall", 0), 4),
                "sig_strict": t["p_value"] < FDR_STRICT,
            })
        time.sleep(1.0)

    # full results table
    cols = ["cluster", "cluster_size", "hub_genes", "source", "term_id", "term_name",
            "FDR", "sig_strict", "term_size", "query_size", "intersection_size",
            "precision", "recall"]
    out_tsv = os.path.join(outdir, "enrichment_per_cluster.tsv")
    with open(out_tsv, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(f"  -> wrote {out_tsv} ({len(rows)} rows)")
    json.dump(rows, open(os.path.join(outdir, "enrichment_per_cluster.json"), "w"), indent=1)
    return rows, clusters, label


if __name__ == "__main__":
    main()
