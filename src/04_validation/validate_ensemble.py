#!/usr/bin/env python
"""validate_ensemble.py — Within-run statistics over a BONESIS 100-solution ensemble.

For one run's SOLUTIONS-100 zip, computes per solution: structural metrics
(nodes, edges, giant%, components, testable experiments) AND validation
(lenient/strict/specific passes, gene accuracy, testable-passed) on the
constant-folded network with in-process MaBoSS. Writes a per-solution TSV and a
distribution summary, so the GTP-picked solution.bnet can be placed within its
ensemble.

Usage: validate_ensemble.py <run_dir> <validation_tsv> <out_tsv> [sample_count]
"""
import sys, os, zipfile, re, tempfile, ast
from collections import defaultdict, Counter
import pandas as pd
import mpbn
sys.path.insert(0, os.path.dirname(__file__))
from constant_fold import fold_constants, parse_validation_genes
from colomoto.minibn import is_constant
import validate_bnet as vb


def structural(text):
    nodes = set(); adj = defaultdict(set); edges = 0
    for line in text.splitlines():
        line = line.strip()
        if not line or "," not in line:
            continue
        g, rule = line.split(",", 1); g = g.strip(); rule = rule.strip(); nodes.add(g)
        if rule in ("0", "1"):
            continue
        for r in (t for t in re.split(r"[!&|()\s]+", rule) if t and t not in ("0", "1")):
            edges += 1; adj[r].add(g); adj[g].add(r)
    par = {n: n for n in nodes}
    def f(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for a in adj:
        for b in adj[a]:
            if a in par and b in par: par[f(a)] = f(b)
    sz = sorted(Counter(f(n) for n in nodes).values(), reverse=True)
    return len(nodes), edges, sz[0], len(sz)


def components(bnet_path):
    bn = mpbn.load(bnet_path); nodes = set(bn); par = {g: g for g in nodes}
    def f(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for g in bn:
        for r in bn[g].symbols:
            r = str(r)
            if r in par: par[f(r)] = f(g)
    grp = defaultdict(list)
    for g in nodes: grp[f(g)].append(g)
    g2c = {}
    for i, c in enumerate(sorted(grp.values(), key=len, reverse=True)):
        for g in c: g2c[g] = i
    return nodes, g2c


def main():
    run_dir, vtsv, out_tsv = sys.argv[1], sys.argv[2], sys.argv[3]
    sc = int(sys.argv[4]) if len(sys.argv) > 4 else 1000
    zpath = [os.path.join(run_dir, f) for f in os.listdir(run_dir)
             if f.startswith("SOLUTIONS-") and f.endswith(".zip")][0]
    protect = parse_validation_genes(vtsv)
    experiments = vb.parse_validation(vtsv)
    df = pd.read_csv(vtsv, sep="\t")
    params = {"sample_count": sc, "max_time": 50, "time_tick": 1, "thread_count": 4}

    rows = []
    with zipfile.ZipFile(zpath) as zf:
        names = sorted((n for n in zf.namelist() if n.endswith(".bnet")),
                       key=lambda s: int(re.search(r"(\d+)", s).group(1)))
        for idx, name in enumerate(names):
            text = zf.read(name).decode()
            nodes_n, edges, giant, ncomp = structural(text)
            with tempfile.TemporaryDirectory() as td:
                sol = os.path.join(td, "sol.bnet"); open(sol, "w").write(text)
                fold = os.path.join(td, "folded.bnet")
                bn = mpbn.load(sol)
                prot = protect & set(bn)
                fold_constants(bn, protect=frozenset(prot))
                kept = [k for k, f in bn.items() if (not is_constant(f)) or (k in prot)]
                for k in list(bn):
                    if k not in kept: del bn[k]
                bn.save(fold)
                grfs = vb.load_network_genes(fold)
                fnodes, g2c = components(fold)
                # testable experiments on the folded network
                testable = set()
                for e, r in df.iterrows():
                    pin = [g for g in ast.literal_eval(r.Perturbed) if g in fnodes]
                    rin = [g for g in ast.literal_eval(r.Readouts) if g in fnodes]
                    if pin and rin and any(g2c[g] in {g2c[x] for x in pin} for g in rin):
                        testable.add(e)
                ini = pd.DataFrame([], index=list(grfs.keys()), columns=["initial"])
                lenient = strict = spec = nilp = tpass = scor = gc = gt = 0
                for exp in experiments:
                    res = vb.test_mutation(fold, grfs, ini, exp["perturbation"],
                                           exp["readouts"], 123456, 8, params,
                                           engine="maboss")
                    if res["passed"] is None:
                        continue
                    scor += 1
                    lenient += int(res["passed"]); strict += int(res["passed_strict"])
                    gc += res["n_correct"]; gt += res["n_total"]
                    if res["passed_strict"]:
                        if str(res["expected_col"]).strip() in ("<nil>", "nan", ""):
                            nilp += 1
                        else:
                            spec += 1
                        if exp["index"] in testable:
                            tpass += 1
            rows.append([idx, nodes_n, edges, round(100*giant/nodes_n, 1), ncomp,
                         scor, lenient, strict, spec, nilp,
                         round(100*gc/gt, 1) if gt else 0, len(testable), tpass])
            print(f"  sol {idx}: edges={edges} giant%={100*giant/nodes_n:.1f} "
                  f"strict={strict} spec={spec} testable={len(testable)} tpass={tpass}",
                  flush=True)
    hdr = ["sol", "nodes", "edges", "giant_pct", "components", "scorable",
           "lenient", "strict", "specific", "nil", "gene_pct", "testable", "testable_passed"]
    pd.DataFrame(rows, columns=hdr).to_csv(out_tsv, sep="\t", index=False)
    print(f"saved {out_tsv} ({len(rows)} solutions)")


if __name__ == "__main__":
    main()
