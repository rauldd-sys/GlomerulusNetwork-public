#!/usr/bin/env python3
"""
build_combined_intervention.py
==============================
Build ONE bin-threshold-independent structural intervention:
  ADD  = union over thresholds of pool-derived edges that resolve conflicts
  DROP = union over thresholds of genes NO pool edge can resolve (the pool ceiling)
then VERIFY (solver-free) that the structural HARD layer is cleared at every threshold.

Protected genes (perturbations + readouts) are NEVER dropped; if any are pool-
unresolvable they are reported separately (they need a full-STRING edge or acceptance).

Writes to a FRESH output dir; reads sweep dirs read-only (never modifies them).

NOTE: structural cleanliness is NECESSARY, not sufficient -- bin0.025 proves a clean
instance can still be UNSAT via reachability.  This produces the structural ceiling;
solvability also depends on the reachability result.
"""
import argparse
import glob
import os
import re

import pandas as pd

import conflict_score as cs

SIGN_NUM = {"+": 1, "-": -1, "?": 2}
SIGN_CHAR = {1: "+", -1: "-", 2: "?"}


def bin_of(d):
    m = re.search(r"_bin([0-9.]+)_", os.path.basename(d))
    return float(m.group(1)) if m else float("nan")


def find_sig(d):
    h = glob.glob(os.path.join(d, "SIGNATURES*bin*"))
    return h[0] if h else None


def protected_genes():
    prot = set()
    try:
        import sys
        sys.path.insert(0, "/projects/mending/Raul/GlomerulusNetwork/src")
        from glomerulus.configs import podocyte as P
        for attr in ("PERTURBED_GENES", "READOUT_GENES", "PROTECTED_GENES"):
            v = getattr(P, attr, None)
            if v:
                prot |= set(v)
    except Exception as e:
        print("  (could not import config protected genes: %s)" % e)
    return prot


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs-glob", required=True)
    ap.add_argument("--pool", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--min-score", type=float, default=0.0)
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    dirs = sorted([d for d in glob.glob(args.runs_glob) if os.path.isdir(d)], key=bin_of)
    base_net = os.path.join(dirs[0], "NETWORK.tsv")
    base_regs, base_nodes = cs.parse_network(base_net, min_score=args.min_score)
    pool = cs.parse_pool(args.pool, min_score=args.min_score)
    prot = protected_genes()

    # ---- derive union edge set + union unresolvable set --------------------
    union_edges = {}                 # (reg, target) -> (sign_char, score)
    union_unres = set()
    per_thr = {}
    for d in dirs:
        sf = find_sig(d)
        if not sf:
            continue
        t = bin_of(d)
        sig, exp = cs.parse_signatures(sf)
        proposals, added_rows, unresolved = cs.add_edges(sig, exp, base_regs, pool, base_nodes)
        for r in added_rows:
            key = (r["preferredName_A"], r["preferredName_B"])
            union_edges.setdefault(key, (SIGN_CHAR[r["sign"]], r["score"]))
        union_unres |= set(unresolved)
        per_thr[t] = (sig, exp)

    drop_set = sorted(union_unres - prot)
    protected_unres = sorted(union_unres & prot)

    # ---- write the intervention -------------------------------------------
    add_df = pd.DataFrame([dict(preferredName_A=a, preferredName_B=b,
                                sign=SIGN_NUM[s], directed=1, score=sc)
                           for (a, b), (s, sc) in union_edges.items()])
    base_df = pd.read_csv(base_net, sep="\t")
    aug_df = pd.concat([base_df, add_df], ignore_index=True) if len(add_df) else base_df
    aug_path = os.path.join(args.out_dir, "augmented_network.tsv")
    aug_df.to_csv(aug_path, sep="\t", index=False)
    add_df.to_csv(os.path.join(args.out_dir, "added_edges.tsv"), sep="\t", index=False)
    pd.Series(drop_set).to_csv(os.path.join(args.out_dir, "dropped_genes.txt"),
                               index=False, header=False)
    pd.Series(protected_unres).to_csv(os.path.join(args.out_dir, "protected_unresolvable_genes.txt"),
                                      index=False, header=False)

    # build augmented regulators (in-memory) for verification
    aug_regs = {g: dict(base_regs.get(g, {})) for g in set(base_regs) | set(pool)}
    for (a, b), (s, sc) in union_edges.items():
        aug_regs[b][a] = s
    aug_nodes = base_nodes | {a for (a, b) in union_edges}

    # ---- verify across thresholds -----------------------------------------
    rows = []
    for t in sorted(per_thr):
        sig, exp = per_thr[t]
        gb, _ = cs.analyze(sig, exp, base_regs, base_nodes)
        hard_before = sum(r["hard_structural"] for r in gb)
        sig_drop = sig.drop(index=[g for g in drop_set if g in sig.index])
        ga, _ = cs.analyze(sig_drop, exp, aug_regs, aug_nodes)
        hard_after = sum(r["hard_structural"] for r in ga)
        rows.append(dict(bin_thres=t, hard_before=hard_before,
                         hard_after_add_and_drop=hard_after))
    res = pd.DataFrame(rows)
    res.to_csv(os.path.join(args.out_dir, "verification.csv"), index=False)

    print("=" * 74)
    print("COMBINED INTERVENTION (single, bin-threshold-independent)")
    print("=" * 74)
    print("ADD  : %d union edges" % len(union_edges))
    print("DROP : %d genes (pool-unresolvable, non-protected)" % len(drop_set))
    print("       %d pool-unresolvable genes are PROTECTED -> NOT dropped: %s"
          % (len(protected_unres), ", ".join(protected_unres) if protected_unres else "(none)"))
    print("-" * 74)
    print(res.to_string(index=False))
    print("-" * 74)
    clean = (res["hard_after_add_and_drop"] == 0).all()
    print("structural layer clean at EVERY threshold: %s" % clean)
    if not clean:
        print("  (residual = protected pool-unresolvable genes kept on purpose)")
    print("\nNOTE: structural-clean is NECESSARY, not sufficient (reachability still gates SAT).")
    print("written to %s/: augmented_network.tsv, added_edges.tsv, dropped_genes.txt,"
          " protected_unresolvable_genes.txt, verification.csv" % args.out_dir)


if __name__ == "__main__":
    main()
