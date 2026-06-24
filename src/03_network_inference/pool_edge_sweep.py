#!/usr/bin/env python3
"""
pool_edge_sweep.py
==================
Per-threshold edge-addition analysis from the pre-FDR pool, answering three things:

  1. Does the pool clear the structural (HARD) layer at each bin threshold?
  2. Are the SAME edges added across thresholds (is a single fixed set justified)?
  3. Where is the pool's CEILING -- which conflicts can NO pre-FDR edge resolve?

For each threshold it derives edges independently (add_edges), then reports:
  hard_before, edges_added, hard_after(own edges), unresolved (= pool limit).
Then it compares edge sets across thresholds (containment/Jaccard/union) and the
union of unresolvable genes (the genes the pool can never fix).
"""
import argparse
import glob
import os
import re

import pandas as pd

import conflict_score as cs

SIGN_CHAR = {1: "+", -1: "-", 2: "?"}


def find_sig(d):
    h = glob.glob(os.path.join(d, "SIGNATURES*bin*"))
    return h[0] if h else None


def bin_of(d):
    m = re.search(r"_bin([0-9.]+)_", os.path.basename(d))
    return float(m.group(1)) if m else float("nan")


def hard_set(sig, exp, regs, nodes):
    gr, _ = cs.analyze(sig, exp, regs, nodes)
    return {r["gene"] for r in gr if r["hard_structural"]}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs-glob", required=True)
    ap.add_argument("--pool", required=True)
    ap.add_argument("--min-score", type=float, default=0.0)
    ap.add_argument("--out", default="pool_edge_sweep")
    args = ap.parse_args()

    dirs = sorted([d for d in glob.glob(args.runs_glob) if os.path.isdir(d)], key=bin_of)
    base_net = os.path.join(dirs[0], "NETWORK.tsv")
    base_regs, base_nodes = cs.parse_network(base_net, min_score=args.min_score)
    pool = cs.parse_pool(args.pool, min_score=args.min_score)

    rows, edge_sets, unresolved_sets, target_to_reg = [], {}, {}, {}
    for d in dirs:
        sf = find_sig(d)
        if not sf:
            continue
        t = bin_of(d)
        sig, exp = cs.parse_signatures(sf)
        hb = hard_set(sig, exp, base_regs, base_nodes)
        proposals, added_rows, unresolved = cs.add_edges(sig, exp, base_regs, pool, base_nodes)
        # augment regulators with the threshold's own edges, re-detect
        aug = {g: dict(base_regs.get(g, {})) for g in set(base_regs) | set(pool)}
        for r in added_rows:
            aug[r["preferredName_B"]][r["preferredName_A"]] = SIGN_CHAR[r["sign"]]
        aug_nodes = base_nodes | {r["preferredName_A"] for r in added_rows}
        ha = hard_set(sig, exp, aug, aug_nodes)
        es = {(r["preferredName_A"], r["preferredName_B"]) for r in added_rows}
        edge_sets[t] = es
        unresolved_sets[t] = set(unresolved)
        for r in added_rows:
            target_to_reg.setdefault(r["preferredName_B"], {})[t] = r["preferredName_A"]
        rows.append(dict(bin_thres=t, hard_before=len(hb), edges_added=len(added_rows),
                         hard_after_own=len(ha), unresolved_pool_limit=len(unresolved),
                         strong=sum(1 for p in proposals if p["strong"])))

    res = pd.DataFrame(rows).sort_values("bin_thres")
    res.to_csv(args.out + ".per_threshold.csv", index=False)

    print("=" * 84)
    print("POOL EDGE ADDITION PER THRESHOLD")
    print("=" * 84)
    print(res.to_string(index=False))

    # ---- (2) are the same edges added across thresholds? -------------------
    thr = sorted(edge_sets)
    union = set().union(*edge_sets.values()) if edge_sets else set()
    inter = set.intersection(*[edge_sets[t] for t in thr]) if thr else set()
    print("\n" + "-" * 84)
    print("EDGE-SET STABILITY ACROSS THRESHOLDS")
    print("  union of all added edges      : %d" % len(union))
    print("  edges common to ALL thresholds: %d" % len(inter))
    print("  nested? (edges(t) subset of edges(t') for t<t'):")
    for i in range(len(thr) - 1):
        a, b = edge_sets[thr[i]], edge_sets[thr[i + 1]]
        sub = a.issubset(b)
        jac = len(a & b) / len(a | b) if (a | b) else 1.0
        print("    bin%-5g -> bin%-5g : |%d| %s |%d|  subset=%s  Jaccard=%.2f"
              % (thr[i], thr[i + 1], len(a), "⊆" if sub else "⊄", len(b), sub, jac))
    # same regulator chosen for a recurrently-conflicted target?
    multi = {g: v for g, v in target_to_reg.items() if len(v) >= 3}
    consistent = sum(1 for g, v in multi.items() if len(set(v.values())) == 1)
    print("  targets conflicted at >=3 thresholds: %d ; same regulator chosen at all: %d (%.0f%%)"
          % (len(multi), consistent, 100 * consistent / max(1, len(multi))))

    # ---- (3) the pool ceiling ----------------------------------------------
    union_unres = set().union(*unresolved_sets.values()) if unresolved_sets else set()
    always_unres = set.intersection(*[unresolved_sets[t] for t in thr if unresolved_sets[t]]) \
        if any(unresolved_sets.values()) else set()
    pd.Series(sorted(union_unres)).to_csv(args.out + ".pool_unresolvable_genes.csv", index=False, header=["gene"])
    print("\n" + "-" * 84)
    print("POOL CEILING (pre-FDR network limit)")
    print("  genes UNRESOLVABLE by the pool (union over thresholds): %d" % len(union_unres))
    print("  genes unresolvable at EVERY threshold they appear     : %d" % len(always_unres))
    print("  -> these need data-drop (--correct) or an edge beyond the pre-FDR PKN (full STRING)")
    print("\nwritten: %s.per_threshold.csv  %s.pool_unresolvable_genes.csv" % (args.out, args.out))


if __name__ == "__main__":
    main()
