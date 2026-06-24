#!/usr/bin/env python3
"""
validate_edge_addition.py
=========================
Cheap go/no-go gate for an edge-addition strategy, computed across the whole
bin-threshold sweep WITHOUT running inference.

Logic: the HARD structural conflict count is a *necessary condition* for SAT
(see conflict_score.py).  So if a fixed set of evidence-backed edges -- derived
once at a chosen "design" threshold (e.g. bin0.5, the worst case) -- drives the
hard-conflict count down at EVERY threshold, that is strong, solver-free evidence
the inference sweep will improve.  If it doesn't, don't spend solver time.

It derives the edge set once (from --derive-at), then re-detects conflicts at
every threshold with BASE vs AUGMENTED network and tabulates before/after.
Because the prior network is bin-threshold-independent, the augmented network is
built once and reused; only the signatures change per threshold.

Usage:
  python validate_edge_addition.py \
     --runs-glob '/.../rawcounts_perexp_allzero_limit100/GPR124_OE+..._STRING0.6_bin*_maxcl3_seed123456' \
     --pool /.../data/podocyte_data/network_w_pert.tsv \
     --derive-at 0.5 --out /tmp/edgeval_rc_s06
"""
import argparse
import glob
import os
import re
import tempfile

import pandas as pd

import conflict_score as cs


def find_sig(run_dir):
    hits = glob.glob(os.path.join(run_dir, "SIGNATURES*bin*"))
    return hits[0] if hits else None


def bin_of(run_dir):
    m = re.search(r"_bin([0-9.]+)_", os.path.basename(run_dir))
    return float(m.group(1)) if m else float("nan")


def hard_counts(sig, experiments, regulators, nodes):
    gene_rows, _ = cs.analyze(sig, experiments, regulators, nodes)
    hard = sum(r["hard_structural"] for r in gene_rows)
    mono = sum(r["monotone_conflict"] for r in gene_rows)
    compat = pd.Series([r["compatibility"] for r in gene_rows]).mean(skipna=True)
    hard_genes = {r["gene"] for r in gene_rows if r["hard_structural"]}
    return hard, mono, compat, hard_genes


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs-glob", required=True, help="glob matching the per-threshold run dirs")
    ap.add_argument("--pool", required=True, help="candidate-edge pool (pre-FDR PKN)")
    ap.add_argument("--derive-at", type=float, default=0.5, help="bin threshold to derive edges from")
    ap.add_argument("--min-score", type=float, default=0.0)
    ap.add_argument("--out", default="edge_validation")
    args = ap.parse_args()

    run_dirs = sorted([d for d in glob.glob(args.runs_glob) if os.path.isdir(d)], key=bin_of)
    if not run_dirs:
        raise SystemExit("no run dirs matched %r" % args.runs_glob)

    # base network is identical across thresholds -> parse once
    base_net = os.path.join(run_dirs[0], "NETWORK.tsv")
    base_regs, base_nodes = cs.parse_network(base_net, min_score=args.min_score)
    pool = cs.parse_pool(args.pool, min_score=args.min_score)

    # --- derive the fixed edge set at the design threshold -------------------
    derive_dir = min(run_dirs, key=lambda d: abs(bin_of(d) - args.derive_at))
    dsig, dexp = cs.parse_signatures(find_sig(derive_dir))
    proposals, added_rows, unresolved = cs.add_edges(dsig, dexp, base_regs, pool, base_nodes)
    print("derived %d edge(s) at bin%.3g  (%d targets, %d unresolved-by-pool)"
          % (len(added_rows), bin_of(derive_dir), len({p["target"] for p in proposals}), len(unresolved)))

    # build augmented network once, parse once
    base_df = pd.read_csv(base_net, sep="\t")
    aug_df = pd.concat([base_df, pd.DataFrame(added_rows)], ignore_index=True) if added_rows else base_df
    tmp = tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False)
    aug_df.to_csv(tmp.name, sep="\t", index=False)
    aug_regs, aug_nodes = cs.parse_network(tmp.name, min_score=args.min_score)
    aug_out = args.out + ".augmented_network.tsv"
    aug_df.to_csv(aug_out, sep="\t", index=False)
    pd.DataFrame(proposals).to_csv(args.out + ".added_edges.csv", index=False)

    # --- validate across every threshold ------------------------------------
    rows = []
    for d in run_dirs:
        sf = find_sig(d)
        if not sf:
            continue
        sig, exp = cs.parse_signatures(sf)
        hb, mb, cb, gb = hard_counts(sig, exp, base_regs, base_nodes)
        ha, ma, ca, ga = hard_counts(sig, exp, aug_regs, aug_nodes)
        rows.append(dict(bin_thres=bin_of(d),
                         hard_before=hb, hard_after=ha, hard_resolved=hb - ha,
                         mono_before=mb, mono_after=ma,
                         compat_before=round(cb, 4), compat_after=round(ca, 4),
                         still_hard_genes=len(ga)))
    res = pd.DataFrame(rows).sort_values("bin_thres")
    res.to_csv(args.out + ".sweep_validation.csv", index=False)

    print("\n" + "=" * 78)
    print("EDGE-ADDITION VALIDATION ACROSS BIN THRESHOLDS  (edges fixed, derived at bin%.3g)"
          % bin_of(derive_dir))
    print("=" * 78)
    print(res.to_string(index=False))
    print("\nReading: hard_after==0 => structural layer clean at that threshold (necessary")
    print("for SAT). Edges are a SINGLE fixed set across the whole sweep.")
    print("\nwritten: %s.sweep_validation.csv  %s.augmented_network.tsv  %s.added_edges.csv"
          % (args.out, args.out, args.out))


if __name__ == "__main__":
    main()
