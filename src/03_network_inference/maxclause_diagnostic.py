#!/usr/bin/env python3
"""
maxclause_diagnostic.py
=======================
Solver-free test of whether `max_maxclause` is the binding constraint, computed
from the binarized SIGNATURES + NETWORK -- no grounding, no clingo.

In bonesis each local function f_g is a DNF (disjunction of clauses); `max_maxclause`
caps the number of clauses.  The fixed-point constraints pin f_g on the rows the
experiments impose: for each experiment e (g not clamped, all regulators measured),
f_g(regvec_e) = final_e[g].  The MINIMAL DNF realizing these rows is bounded:

    #clauses_needed  <=  (number of DISTINCT regulator-input vectors with output 1),
    and = constant (<=1 clause) if there are no output-0 rows.

So if that upper bound is <= maxclause for EVERY gene, then maxclause is provably
sufficient for the fixed-point layer -> a non-structural UNSAT at this binarization
is REACHABILITY (init->final), not the clause cap.  With only a handful of
experiments each gene has very few rows, so this is the decisive cheap check.

Usage:
  python maxclause_diagnostic.py --signatures SIG.csv --network NET.tsv --maxclause 3
"""
import argparse

import pandas as pd

import conflict_score as cs


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--signatures", required=True)
    ap.add_argument("--network", required=True)
    ap.add_argument("--maxclause", type=int, default=3)
    ap.add_argument("--min-score", type=float, default=0.0)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    sig, exps = cs.parse_signatures(args.signatures)
    regs, nodes = cs.parse_network(args.network, min_score=args.min_score)
    pert_of = {e["name"]: e["pert"] for e in exps}
    finals = {e["name"]: cs.experiment_state(sig, e, "final_col") for e in exps}

    rows = []
    for g in sorted(set(sig.index) & nodes):
        R = sorted(regs.get(g, {}))
        pos, neg = set(), set()                      # distinct regulator-input vectors by output
        for e in exps:
            n = e["name"]
            if pert_of[n] == g or g not in finals[n]:
                continue
            st = finals[n]
            if R and not all(r in st for r in R):     # incomplete row -> don't-care, skip
                continue
            vec = tuple(st[r] for r in R) if R else ()
            (pos if st[g] == 1 else neg).add(vec)
        # clauses needed to fit the fixed-point rows:
        #   no 0-rows -> constant-1 (<=1 clause); no 1-rows -> constant-0 (0 clauses)
        #   else <= #distinct 1-rows
        if len(pos) == 0:
            clause_ub = 0
        elif len(neg) == 0:
            clause_ub = 1
        else:
            clause_ub = len(pos)
        rows.append(dict(gene=g, n_regulators=len(R),
                         distinct_1_rows=len(pos), distinct_0_rows=len(neg),
                         clause_upper_bound=clause_ub))

    df = pd.DataFrame(rows)
    over = df[df["clause_upper_bound"] > args.maxclause]
    if args.out:
        df.to_csv(args.out, index=False)

    print("=" * 70)
    print("MAXCLAUSE DIAGNOSTIC (solver-free)   maxclause=%d" % args.maxclause)
    print("=" * 70)
    print("genes analysed              : %d" % len(df))
    print("max clause upper-bound seen : %d" % (df["clause_upper_bound"].max() if len(df) else 0))
    print("genes needing > maxclause   : %d" % len(over))
    print("-" * 70)
    if len(over) == 0:
        print("=> max_maxclause=%d is PROVABLY SUFFICIENT for the fixed-point layer." % args.maxclause)
        print("   The clause cap is NOT the blocker at this binarization.")
        print("   A non-structural UNSAT here is therefore REACHABILITY (init->final).")
    else:
        print("=> %d gene(s) need > %d clauses for their fixed-point rows -> maxclause IS")
        print("   a (or the) blocker; raising it would be required (if it could ground).")
        print(over.sort_values("clause_upper_bound", ascending=False).head(25).to_string(index=False))


if __name__ == "__main__":
    main()
