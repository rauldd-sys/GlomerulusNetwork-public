#!/usr/bin/env python
"""constant_fold.py — Dynamics-preserving constant folding of a .bnet solution.

Boolean solutions inferred by NORDic/BONESIS carry many *structurally constant*
nodes (genes with no regulators, fixed to their binarized value) plus nodes that
*become* constant once those are propagated. These inflate the node count without
adding dynamics. MaBoSS only compiles networks with <= 1024 nodes, so our larger
connected networks (1086-1784 nodes) cannot be simulated with MaBoSS as-is.

This script propagates constants to a fixpoint (mpbn/minibn semantics) and writes a
reduced .bnet whose dynamics on the remaining nodes are identical. The constant
nodes are dropped and their values baked into the surviving rules.

Validation caveat
-------------------------------------------------------
If a *perturbed* gene is constant-folded, its value is substituted out of every
downstream rule, so forcing it ON/OFF in MaBoSS would no longer propagate. The
same loss would hide *readout* genes that fold to a constant. So any gene we will
later perturb or read out must be PROTECTED: kept as an explicit network node.
Protected nodes still get other constants substituted into their own rule (so they
never dangle), but they are never themselves treated as a constant for other nodes.

Usage
-----
    # fold protecting every perturbed/readout gene in a validation set
    python constant_fold.py --bnet solution_connected.bnet \
        --out solution_folded.bnet --protect-tsv Pert_genes_val_PEC.tsv

    # fold protecting an explicit gene list (union with --protect-tsv if both given)
    python constant_fold.py --bnet solution.bnet --out folded.bnet \
        --protect NPHS2,TRPC6,WT1

    # pure generic fold (no protection) — smallest possible core
    python constant_fold.py --bnet solution.bnet --out folded.bnet
"""

import argparse
import ast
import json
import os

import pandas as pd
import mpbn
from colomoto.minibn import is_constant


def parse_validation_genes(tsv_path):
    """Return the set of all Perturbed + Readout gene names in a validation TSV.

    NaN readout values are kept here (we only need the gene *names* to protect);
    'NaN' string values are simply gene names whose expected value is unknown.
    """
    df = pd.read_csv(tsv_path, sep="\t")
    genes = set()
    for _, row in df.iterrows():
        genes |= set(ast.literal_eval(row["Perturbed"]).keys())
        genes |= set(ast.literal_eval(row["Readouts"]).keys())
    return genes


def fold_constants(bn, protect=frozenset()):
    """Propagate constants to a fixpoint, in place, protecting `protect`.

    Mirrors colomoto.minibn.propagate_constants but (a) never promotes a protected
    node to a constant for other nodes, and (b) STILL substitutes known constants
    into protected nodes' own rules so they never reference a dropped node.

    Returns the dict {protected_or_kept_node: ...} unchanged; the real outputs are
    read back off `bn` by the caller.
    """
    # Seed with structural constants that are not protected.
    csts = {
        bn.v(i): (bn.ba.TRUE if bool(f) else bn.ba.FALSE)
        for i, f in bn.constants().items()
        if i not in protect
    }
    while csts:
        new_csts = {}
        for a, fa in bn.items():
            # Process a node's rule if it is not already constant, OR if it is
            # protected (so protected rules also get constants substituted in).
            if (not is_constant(fa)) or (a in protect):
                fa = fa.subs(csts).simplify()
                bn[a] = fa
                if is_constant(bn[a]) and (a not in protect):
                    new_csts[bn.v(a)] = bn[a]
        csts = new_csts
    return bn


def main():
    ap = argparse.ArgumentParser(
        description="Dynamics-preserving constant folding of a .bnet for MaBoSS."
    )
    ap.add_argument("--bnet", required=True, help="Input .bnet solution")
    ap.add_argument("--out", required=True, help="Output folded .bnet")
    ap.add_argument(
        "--protect-tsv",
        default=None,
        help="Validation TSV; protect all Perturbed+Readout genes",
    )
    ap.add_argument(
        "--protect", default=None, help="Comma-separated extra gene names to protect"
    )
    ap.add_argument(
        "--manifest",
        default=None,
        help="Output JSON manifest (default: <out>.manifest.json)",
    )
    ap.add_argument("-v", "--verbose", action="store_true")
    args = ap.parse_args()

    bn = mpbn.load(args.bnet)
    all_nodes = set(bn)
    n_before = len(all_nodes)

    # Build the protected set (intersected with the actual network nodes).
    protect = set()
    if args.protect_tsv:
        protect |= parse_validation_genes(args.protect_tsv)
    if args.protect:
        protect |= {g.strip() for g in args.protect.split(",") if g.strip()}
    protect &= all_nodes
    protect_missing = set()
    if args.protect_tsv or args.protect:
        requested = set()
        if args.protect_tsv:
            requested |= parse_validation_genes(args.protect_tsv)
        if args.protect:
            requested |= {g.strip() for g in args.protect.split(",") if g.strip()}
        protect_missing = requested - all_nodes

    fold_constants(bn, protect=frozenset(protect))

    # Partition nodes after folding.
    kept, dropped_constants = [], {}
    protected_frozen = {}  # protected nodes that ended up constant (frozen value)
    for k, f in bn.items():
        const = is_constant(f)
        if (not const) or (k in protect):
            kept.append(k)
            if const and k in protect:
                protected_frozen[k] = int(bool(f))
        else:
            dropped_constants[k] = int(bool(f))

    # Drop the non-protected constant nodes; surviving rules are closed over `kept`.
    for k in list(bn):
        if k not in kept:
            del bn[k]

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    bn.save(args.out)

    # Sanity: every reference in every surviving rule must be a kept node.
    kept_set = set(kept)
    reloaded = mpbn.load(args.out)
    dangling = set()
    for k in reloaded:
        for var in reloaded[k].symbols:
            if str(var) not in kept_set:
                dangling.add(str(var))
    assert not dangling, f"dangling references to dropped nodes: {sorted(dangling)}"

    manifest = {
        "input_bnet": os.path.abspath(args.bnet),
        "output_bnet": os.path.abspath(args.out),
        "n_before": n_before,
        "n_after": len(kept),
        "n_dropped": len(dropped_constants),
        "maboss_ok": len(kept) <= 1024,
        "n_protected": len(protect),
        "protected": sorted(protect),
        "protected_missing_from_network": sorted(protect_missing),
        "protected_frozen_to_constant": protected_frozen,
        "dropped_constants": dropped_constants,
    }
    manifest_path = args.manifest or (args.out + ".manifest.json")
    with open(manifest_path, "w") as f:
        json.dump(manifest, f, indent=2)

    print(
        f"[constant_fold] {os.path.basename(args.bnet)}: "
        f"{n_before} -> {len(kept)} nodes "
        f"(dropped {len(dropped_constants)} constants; protected {len(protect)}; "
        f"MaBoSS {'OK' if manifest['maboss_ok'] else 'STILL >1024'})"
    )
    if args.verbose and protected_frozen:
        print(f"  protected genes frozen to a constant: {protected_frozen}")
    if args.verbose and protect_missing:
        print(f"  WARNING protected genes not in network: {sorted(protect_missing)}")
    print(f"  wrote {args.out}\n  wrote {manifest_path}")


if __name__ == "__main__":
    main()
