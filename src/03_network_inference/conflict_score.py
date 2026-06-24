#!/usr/bin/env python3
"""
conflict_score.py
=================
Structural compatibility / conflict score for NORDic/BONESIS Boolean-network
inference, computed directly from the binarized experimental data (SIGNATURES)
and the signed prior network (NETWORK.tsv) -- BEFORE launching a solve.

Why this is sound
-----------------
NORDic encodes, per experiment e whose perturbation clamps gene `pert` to `c`
(NORDic/UTILS/utils_grn.py, build_BO):

    with BO.mutant({pert: c}) as m:
        final_FP = m.fixed(~m.obs("Exp_final"))     # final is a FIXED POINT of the mutant net
        ~m.obs("Exp_init") >= final_FP              # final reachable from init (MOST PERMISSIVE)

Under Most-Permissive semantics the reachability `>=` is the maximally permissive
over-approximation, so the binding constraint is the FIXED-POINT condition on the
FINAL states.  That condition decouples per gene g, because the final states are
GIVEN data and the only free object is the function f_g (functions are not shared
across genes):

    for every experiment e where g is measured and g != pert(e):
        f_g( final_e restricted to regulators(g), clamps applied )  ==  final_e[g]

=> If two experiments hand f_g the SAME regulator inputs but require DIFFERENT
   outputs, no Boolean function satisfies both: provably UNSAT, localized to g.

This is a SOUND NECESSARY condition for the full reachability problem: adding the
init->final reachability and the max_maxclause cap can only make it harder, never
easier.  So a gene flagged "structural" here is a guaranteed obstruction; a gene
that passes is only *not yet* ruled out.

Three layers are reported
-------------------------
  HARD   (structural)  : same regulator inputs, different final -> impossible.
                         Special case Reg(g)=empty with non-constant finals
                         (the zero-indegree cause).  Sign-INDEPENDENT.
  HARD*  (monotone)    : only when ALL regulators of g have a known sign (+/-);
                         a sign-fixed monotonicity violation.  Rare here because
                         most PKN edges are unsigned (sign=2).
  SOFT   (tension)     : init != final demands (your "transition" case).  Lives in
                         MPBN reachability; reported as a diagnostic, NOT counted
                         as a contradiction.

Soundness guards
----------------
  * Clamp folding: in experiment e the perturbed gene is forced to its clamp value
    in BOTH init and final before regulator inputs are read (utils_grn.py:506).
  * Don't-care escape: a HARD conflict is declared only when EVERY regulator of g
    is measured in both experiments; one unmeasured regulator is a free separating
    bit, so the pair is downgraded to soft.  We never over-claim UNSAT.

Usage
-----
  python conflict_score.py \
      --signatures SIGNATURES_*.csv \
      --network    NETWORK.tsv \
      --out        conflict_report

Writes <out>.gene_scores.csv and <out>.conflicts.csv and prints a summary.
"""
import argparse
import itertools
import os
from collections import defaultdict

import numpy as np
import pandas as pd


# --------------------------------------------------------------------------- #
# Parsing                                                                      #
# --------------------------------------------------------------------------- #
def parse_signatures(path):
    """SIGNATURES csv: index=gene, columns = 'initial_<cell>' and '<pert>_<KD|OE>_<cell>'.

    Returns
    -------
    sig : DataFrame (gene x column), values in {0.0, 1.0, NaN}
    experiments : list of dicts {name, pert, clamp, cell, init_col, final_col}
    """
    sig = pd.read_csv(path, index_col=0)
    experiments = []
    for col in sig.columns:
        if col.startswith("initial_"):
            continue
        parts = col.split("_")            # mirrors utils_grn.py: split("_")[0], [1], [-1]
        pert, ptype, cell = parts[0], parts[1], parts[-1]
        clamp = 0 if ptype == "KD" else 1
        init_col = "initial_" + cell
        if init_col not in sig.columns:
            raise ValueError("missing init column %r for experiment %r" % (init_col, col))
        experiments.append(dict(name=col, pert=pert, clamp=clamp, cell=cell,
                                init_col=init_col, final_col=col))
    return sig, experiments


def parse_network(path, min_score=0.0):
    """NETWORK.tsv: preferredName_A -> preferredName_B, sign in {1,-1,2}, directed.

    NETWORK.tsv is the UNFILTERED prior; NORDic keeps only edges with STRING
    `score >= string_args.score` (e.g. 0.6 for a STRING0.6 run) and drops genes
    left isolated.  Pass min_score to reproduce the solver's actual candidate set.

    Returns
    -------
    regulators : dict  gene -> {regulator: sign_char}, sign_char in {'+','-','?'}
    nodes      : set of gene symbols that remain non-isolated after the score cut
    """
    net = pd.read_csv(path, sep="\t")
    if min_score > 0 and "score" in net.columns:
        net = net[net["score"] >= min_score]
    a_col, b_col = "preferredName_A", "preferredName_B"
    sign_map = {1: "+", -1: "-", 2: "?"}
    regulators = defaultdict(dict)
    nodes = set()
    for a, b, s in zip(net[a_col], net[b_col], net["sign"]):
        nodes.add(a); nodes.add(b)
        sc = sign_map.get(int(s), "?")
        # If a regulator already present with a different known sign, demote to '?'
        if b in regulators and a in regulators[b] and regulators[b][a] != sc:
            regulators[b][a] = "?"
        else:
            regulators[b][a] = sc
    return regulators, nodes


# --------------------------------------------------------------------------- #
# Core analysis                                                               #
# --------------------------------------------------------------------------- #
def experiment_state(sig, exp, which):
    """Return {gene: 0/1} for the init or final state of `exp`, clamp applied.

    `which` is 'init_col' or 'final_col'.  NaN genes are omitted (unmeasured).
    The perturbed gene is forced to its clamp value (utils_grn.py:506).
    """
    col = sig[exp[which]]
    state = {g: int(v) for g, v in col.items() if not pd.isna(v)}
    state[exp["pert"]] = exp["clamp"]          # clamp fold (both init and final)
    return state


def impure_classes(finals, pert_of, regulators, target_genes):
    """For each target gene, the structural (identity) impure input classes.

    finals      : {exp_name: {gene: 0/1}}  (clamp already folded in)
    pert_of     : {exp_name: perturbed_gene}
    target_genes: genes to inspect
    Returns {gene: [class, ...]} where a class is a list of (exp_name, output)
    sharing one fully-measured regulator vector but carrying BOTH outputs.
    Mirrors analyze()'s HARD rule (don't-care guard: every regulator measured).
    """
    out = {}
    for g in target_genes:
        regs = sorted(regulators.get(g, {}))
        classes = defaultdict(list)
        for name, state in finals.items():
            if pert_of[name] == g:                  # g clamped here -> f_g unconstrained
                continue
            if g not in state:                      # g unmeasured -> no row
                continue
            if regs:
                if not all(r in state for r in regs):
                    continue                        # incomplete row -> don't-care (sound)
                key = tuple(state[r] for r in regs)
            else:
                key = ()                            # zero-indegree: single class
            classes[key].append((name, state[g]))
        imp = [v for v in classes.values() if len({o for _, o in v}) > 1]
        if imp:
            out[g] = imp
    return out


def greedy_correction(sig, experiments, regulators, nodes):
    """Greedy minimal set of (gene, experiment) calls to un-set (-> NaN) so that
    the HARD structural layer becomes clean.

    Model: each impure class must be purified.  An experiment e is removed from a
    target g's accounting by dropping EITHER the target call (g, e) OR any regulator
    call (r, e), r in Reg(g) -- the latter makes g's row at e incomplete (don't-care).
    One regulator drop can purify several targets at once, so this is a hitting set;
    greedy picks the cell that reduces total impurity = sum_classes min(#0, #1) most.
    Dropping calls is monotone (never creates conflicts), so we verify by re-detecting.

    Returns (corrections, corrected_sig).
    """
    work = sig.copy()
    pert_of = {e["name"]: e["pert"] for e in experiments}
    final_col = {e["name"]: e["final_col"] for e in experiments}
    cand_genes = sorted(set(work.index) & nodes)
    corrections = []

    def current_finals():
        return {e["name"]: experiment_state(work, e, "final_col") for e in experiments}

    while True:
        finals = current_finals()
        imp = impure_classes(finals, pert_of, regulators, cand_genes)
        total = sum(min(sum(o == 0 for _, o in cls), sum(o == 1 for _, o in cls))
                    for cls_list in imp.values() for cls in cls_list)
        if total == 0:
            break
        # score every candidate cell by how much impurity its removal eliminates
        scores = defaultdict(int)
        roles = defaultdict(set)
        for g, cls_list in imp.items():
            regs_g = sorted(regulators.get(g, {}))
            for cls in cls_list:
                c0 = sum(o == 0 for _, o in cls)
                c1 = sum(o == 1 for _, o in cls)
                for ename, o in cls:
                    reduces = (c0 <= c1) if o == 0 else (c1 <= c0)
                    if not reduces:                 # removing a strict-majority member doesn't lower min
                        continue
                    if pert_of[ename] != g:         # target-call drop (g is not clamped here)
                        scores[(g, ename)] += 1
                        roles[(g, ename)].add("target:%s" % g)
                    for r in regs_g:                # regulator-call drops
                        if pert_of[ename] != r:
                            scores[(r, ename)] += 1
                            roles[(r, ename)].add("reg->%s" % g)
        # pick max impact; on ties prefer a cell that acts as a target (more interpretable)
        (gene_x, ename), delta = max(
            scores.items(),
            key=lambda kv: (kv[1], any(s.startswith("target:") for s in roles[kv[0]])))
        work.loc[gene_x, final_col[ename]] = np.nan
        corrections.append(dict(
            drop_gene=gene_x, in_experiment=ename, conflicts_resolved=delta,
            acts_as=";".join(sorted(roles[(gene_x, ename)]))))
    return corrections, work


def parse_pool(path, min_score=0.0):
    """Parse a candidate-edge pool (e.g. the pre-FDR PKN network_w_pert.tsv).

    Returns {gene: {regulator: (sign_char, score)}}.  Same columns as NETWORK.tsv.
    """
    net = pd.read_csv(path, sep="\t")
    if min_score > 0 and "score" in net.columns:
        net = net[net["score"] >= min_score]
    sign_map = {1: "+", -1: "-", 2: "?"}
    pool = defaultdict(dict)
    for a, b, s, sc in zip(net["preferredName_A"], net["preferredName_B"],
                           net["sign"], net["score"]):
        sc_char = sign_map.get(int(s), "?")
        prev = pool[b].get(a)
        if prev is None or sc > prev[1]:                # keep the higher-scored copy
            pool[b][a] = (sc_char, float(sc))
    return pool


def _impurity_total(classes_by_gene):
    return sum(min(sum(o == 0 for _, o in cls), sum(o == 1 for _, o in cls))
               for classes in classes_by_gene.values() for cls in classes)


def add_edges(sig, experiments, base_regs, pool_regs, nodes):
    """Propose new regulator edges (from `pool_regs`) that resolve structural
    conflicts by giving the function a distinguishing input -- the dual of dropping
    a call.  Only edges already in the candidate pool are proposed (e.g. pre-FDR PKN
    edges pruned by the FDR filter), so every proposal is evidence-backed, not invented.

    A candidate regulator x->g resolves an impure class C of g iff, once x is added,
    x's value within C determines the output (no x-value mapping to both outputs).
    'strong' = x is measured (non-NaN) in every conflicting experiment, so the
    separation is real data, not the solver's free choice over an unmeasured value.

    Returns (proposals, added_edge_rows).
    """
    measured = set(sig.index)
    pert_of = {e["name"]: e["pert"] for e in experiments}
    finals = {e["name"]: experiment_state(sig, e, "final_col") for e in experiments}
    aug = {g: dict(base_regs.get(g, {})) for g in set(base_regs) | set(pool_regs)}
    targets = sorted(impure_classes(finals, pert_of, base_regs,
                                    sorted(measured & nodes)).keys())
    proposals, added_rows, unresolved = [], [], []

    for g in targets:
        cands = [x for x in pool_regs.get(g, {})
                 if x not in base_regs.get(g, {}) and x in measured and x != g]
        if not cands:
            unresolved.append(g)
            continue
        while True:
            imp = impure_classes(finals, pert_of, aug, [g]).get(g, [])
            if not imp:
                break
            cur = _impurity_total({g: imp})
            conflict_exps = {e for cls in imp for e, _ in cls}
            best, best_key = None, None
            for x in cands:
                if x in aug[g]:
                    continue
                test = dict(aug); test[g] = {**aug[g], x: pool_regs[g][x][0]}
                imp2 = impure_classes(finals, pert_of, test, [g]).get(g, [])
                red = cur - _impurity_total({g: imp2})
                if red <= 0:
                    continue
                strong = all(x in finals[e] for e in conflict_exps)
                key = (len(imp) - len(imp2), red, strong, pool_regs[g][x][1])
                if best_key is None or key > best_key:
                    best, best_key = x, key
            if best is None:                            # pool exhausted, g still impure
                unresolved.append(g)
                break
            sgn, scr = pool_regs[g][best]
            aug[g] = {**aug[g], best: sgn}
            proposals.append(dict(target=g, add_regulator=best, sign=sgn, score=round(scr, 3),
                                  conflicts_resolved=best_key[0], strong=best_key[2]))
            added_rows.append(dict(preferredName_A=best, preferredName_B=g,
                                   sign={"+": 1, "-": -1, "?": 2}[sgn],
                                   directed=1, score=scr))
    return proposals, added_rows, sorted(set(unresolved))


def analyze(sig, experiments, regulators, nodes):
    """Per-gene structural / monotone / soft analysis.

    Returns (gene_rows, conflict_rows) as lists of dicts.
    """
    # Pre-compute clamped final and init states for every experiment.
    finals = {e["name"]: experiment_state(sig, e, "final_col") for e in experiments}
    inits  = {e["name"]: experiment_state(sig, e, "init_col")  for e in experiments}
    clamp_of = {e["name"]: (e["pert"], e["clamp"]) for e in experiments}

    genes = sorted((set(sig.index) & nodes))
    gene_rows, conflict_rows = [], []

    for g in genes:
        regs = sorted(regulators.get(g, {}).keys())
        signs = [regulators[g][r] for r in regs] if regs else []
        all_signed = bool(regs) and all(s in "+-" for s in signs)

        # Experiments that actually constrain f_g: g measured and g not clamped.
        rows = []   # (exp_name, regvec_tuple_or_None_if_incomplete, output)
        for e in experiments:
            name = e["name"]
            if clamp_of[name][0] == g:          # g is the perturbed gene -> f_g unconstrained here
                continue
            if g not in finals[name]:           # g unmeasured -> no row
                continue
            out = finals[name][g]
            fin = finals[name]
            if regs and all(r in fin for r in regs):
                regvec = tuple(fin[r] for r in regs)        # fully measured -> usable for HARD
            else:
                regvec = None                               # don't-care escape -> soft only
            rows.append((name, regvec, out))

        n_constraints = len(rows)

        # ----- HARD structural: same complete regvec, different output --------
        classes = defaultdict(list)             # regvec -> [(exp, out), ...]
        for name, regvec, out in rows:
            if regvec is not None:
                classes[regvec].append((name, out))
            elif not regs:                      # zero-regulator gene: single class ()
                classes[()].append((name, out))
        impure = {k: v for k, v in classes.items() if len({o for _, o in v}) > 1}
        hard = len(impure) > 0
        zero_reg = (len(regs) == 0)

        for regvec, members in impure.items():
            outs = {o for _, o in members}
            ex0 = next(n for n, o in members if o == 0)
            ex1 = next(n for n, o in members if o == 1)
            conflict_rows.append(dict(
                gene=g, type=("structural_zero_indegree" if zero_reg else "structural"),
                exp_a=ex0, exp_b=ex1, shared_regulators=";".join(regs) if regs else "(none)",
                shared_input=";".join(map(str, regvec)) if regvec else "(none)",
                out_a=0, out_b=1))

        # ----- HARD* monotone (only if every regulator sign known) ------------
        monotone = False
        if all_signed:
            complete = [(n, rv, o) for n, rv, o in rows if rv is not None]
            for (na, va, oa), (nb, vb, ob) in itertools.combinations(complete, 2):
                if oa == ob:
                    continue
                # orient each axis: activator '+' keeps value, repressor '-' flips.
                oa_vec = tuple(v if s == "+" else 1 - v for v, s in zip(va, signs))
                ob_vec = tuple(v if s == "+" else 1 - v for v, s in zip(vb, signs))
                le_ab = all(x <= y for x, y in zip(oa_vec, ob_vec))
                le_ba = all(y <= x for x, y in zip(oa_vec, ob_vec))
                # monotone f needs: x<=y => f(x)<=f(y).  Violation if ordered but outputs invert.
                if (le_ab and oa > ob) or (le_ba and ob > oa):
                    monotone = True
                    conflict_rows.append(dict(
                        gene=g, type="monotone", exp_a=na, exp_b=nb,
                        shared_regulators=";".join(regs),
                        shared_input="%s|%s" % (";".join(map(str, va)), ";".join(map(str, vb))),
                        out_a=oa, out_b=ob))

        # ----- SOFT tension: init != final under perturbation (diagnostic) ----
        soft = 0
        switch_dirs = set()
        for e in experiments:
            name = e["name"]
            if clamp_of[name][0] == g:
                continue
            if g in inits[name] and g in finals[name] and inits[name][g] != finals[name][g]:
                soft += 1
                switch_dirs.add("up" if finals[name][g] > inits[name][g] else "down")
        # mixed up/down demands across experiments = genuine reachability tension
        soft_mixed = len(switch_dirs) > 1

        # ----- compatibility score in [0,1] ----------------------------------
        used = sum(len(v) for v in classes.values())
        if used == 0:
            compat = np.nan
        else:
            pure_mass = sum(max(sum(o == 0 for _, o in v), sum(o == 1 for _, o in v))
                            for v in classes.values())
            compat = pure_mass / used

        gene_rows.append(dict(
            gene=g, n_regulators=len(regs), n_constraints=n_constraints,
            n_input_classes=len(classes), n_impure_classes=len(impure),
            hard_structural=hard, zero_indegree_infeasible=(zero_reg and hard),
            monotone_conflict=monotone, all_regulators_signed=all_signed,
            soft_tension=soft, soft_mixed_direction=soft_mixed,
            compatibility=round(compat, 4) if compat == compat else np.nan))

    return gene_rows, conflict_rows


# --------------------------------------------------------------------------- #
# Report                                                                       #
# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--signatures", required=True, help="SIGNATURES_*.csv")
    ap.add_argument("--network", required=True, help="NETWORK.tsv (signed prior)")
    ap.add_argument("--min-score", type=float, default=0.0,
                    help="Edge score cut. LEAVE AT 0 for runs that pass a directed "
                         "network_fname (NORDic does NOT score-filter then; functions.py:428 "
                         "branch is skipped, all edges kept as +/-1). Only set this to emulate "
                         "a STRING-built run (network_fname=None).")
    ap.add_argument("--out", default="conflict_report", help="output prefix")
    ap.add_argument("--correct", action="store_true",
                    help="compute a greedy minimal correction set (gene-calls to drop)")
    ap.add_argument("--add-edge", metavar="POOL.tsv",
                    help="propose evidence-backed regulator edges from this candidate pool "
                         "(e.g. the pre-FDR PKN network_w_pert.tsv) to resolve conflicts")
    args = ap.parse_args()

    sig, experiments = parse_signatures(args.signatures)
    regulators, nodes = parse_network(args.network, min_score=args.min_score)
    gene_rows, conflict_rows = analyze(sig, experiments, regulators, nodes)

    gdf = pd.DataFrame(gene_rows).sort_values(
        ["hard_structural", "monotone_conflict", "compatibility"],
        ascending=[False, False, True])
    cdf = pd.DataFrame(conflict_rows)
    gdf.to_csv(args.out + ".gene_scores.csv", index=False)
    cdf.to_csv(args.out + ".conflicts.csv", index=False)

    n_genes = len(gdf)
    n_hard = int(gdf["hard_structural"].sum()) if n_genes else 0
    n_zero = int(gdf["zero_indegree_infeasible"].sum()) if n_genes else 0
    n_mono = int(gdf["monotone_conflict"].sum()) if n_genes else 0
    n_soft = int((gdf["soft_tension"] > 0).sum()) if n_genes else 0
    sig_only = sorted(set(sig.index) - nodes)
    instance_compat = float(np.nanmean(gdf["compatibility"])) if n_genes else float("nan")

    print("=" * 70)
    print("CONFLICT / COMPATIBILITY REPORT")
    print("=" * 70)
    print("experiments analysed : %d  (%s)" % (
        len(experiments), ", ".join(e["name"] for e in experiments)))
    print("genes analysed       : %d  (network nodes present in signatures)" % n_genes)
    print("signature genes off-network (ignored by solver): %d" % len(sig_only))
    print("-" * 70)
    print("HARD structural infeasible genes : %d   <-- provable UNSAT obstructions" % n_hard)
    print("   of which zero-indegree        : %d" % n_zero)
    print("HARD* monotone (sign-fixed)      : %d   <-- only fully-signed genes" % n_mono)
    print("SOFT init->final tension (genes) : %d   <-- diagnostic, not UNSAT" % n_soft)
    print("instance fixed-point compatibility (mean per-gene purity): %.4f" % instance_compat)
    print("-" * 70)
    if n_hard:
        print("Top structural obstructions (drop/repair these to unblock the solve):")
        cols = ["gene", "n_regulators", "n_constraints", "n_impure_classes", "compatibility"]
        print(gdf[gdf["hard_structural"]][cols].head(25).to_string(index=False))
    else:
        print("No HARD structural obstruction in the fixed-point relaxation.")
        print("If the instance is still UNSAT, the cause is reachability or the")
        print("max_maxclause cap, not a per-gene final-state contradiction.")
    print("\nwritten: %s.gene_scores.csv  %s.conflicts.csv" % (args.out, args.out))

    # ----- greedy minimal correction set ---------------------------------- #
    if args.correct and n_hard:
        corrections, fixed_sig = greedy_correction(sig, experiments, regulators, nodes)
        # verify: re-detect on the corrected matrix -> HARD layer must be clean
        _, ver_conf = analyze(fixed_sig, experiments, regulators, nodes)
        residual = sum(1 for c in ver_conf if c["type"].startswith("structural"))
        residual_mono = sum(1 for c in ver_conf if c["type"] == "monotone")
        kdf = pd.DataFrame(corrections)
        kdf.to_csv(args.out + ".correction_set.csv", index=False)
        n_targets = sum(any(s.startswith("target:") for s in c["acts_as"].split(";"))
                        for c in corrections)
        print("-" * 70)
        print("GREEDY MINIMAL CORRECTION SET")
        print("  un-set %d gene-call(s) (-> NaN) to clear the HARD structural layer" % len(corrections))
        print("  (%d act as the conflicted target, %d only as a shared regulator)"
              % (n_targets, len(corrections) - n_targets))
        print("  VERIFY after correction -> structural=%d  monotone=%d" % (residual, residual_mono))
        assert residual == 0, "greedy did not clear the structural layer (bug)"
        print(kdf.to_string(index=False))
        print("\nwritten: %s.correction_set.csv" % args.out)

    # ----- evidence-backed edge additions --------------------------------- #
    if args.add_edge and n_hard:
        pool = parse_pool(args.add_edge, min_score=args.min_score)
        proposals, added_rows, unresolved = add_edges(sig, experiments, regulators, pool, nodes)
        # verify on the AUGMENTED network: added regulators become nodes too, so any
        # conflict introduced on a restored regulator gene is surfaced, not hidden.
        added_df = pd.DataFrame(added_rows)
        base_df = pd.read_csv(args.network, sep="\t")
        aug_df = pd.concat([base_df, added_df], ignore_index=True) if len(added_df) else base_df
        aug_net_path = args.out + ".augmented_network.tsv"
        aug_df.to_csv(aug_net_path, sep="\t", index=False)
        pd.DataFrame(proposals).to_csv(args.out + ".added_edges.csv", index=False)

        aug_regs, aug_nodes = parse_network(aug_net_path, min_score=args.min_score)
        _, ver = analyze(sig, experiments, aug_regs, aug_nodes)
        res_struct = len({c["gene"] for c in ver if c["type"].startswith("structural")})
        res_mono = len({c["gene"] for c in ver if c["type"] == "monotone"})
        n_strong = sum(1 for p in proposals if p["strong"])
        print("-" * 70)
        print("EVIDENCE-BACKED EDGE ADDITIONS  (pool: %s)" % os.path.basename(args.add_edge))
        print("  proposed %d new edge(s) into %d conflicted gene(s); %d are 'strong' "
              "(measured separation, not free-value)" %
              (len(proposals), len({p["target"] for p in proposals}), n_strong))
        print("  %d gene(s) NOT resolvable from this pool: %s" %
              (len(unresolved), ", ".join(unresolved[:15]) + (" ..." if len(unresolved) > 15 else "")))
        print("  VERIFY on augmented network -> HARD structural genes=%d  monotone=%d (was %d / %d)"
              % (res_struct, res_mono, n_hard, n_mono))
        if proposals:
            print(pd.DataFrame(proposals).sort_values(
                ["strong", "conflicts_resolved", "score"], ascending=False).head(30).to_string(index=False))
        print("\nwritten: %s  (feed as network_fname)\n         %s.added_edges.csv"
              % (aug_net_path, args.out))


if __name__ == "__main__":
    main()
