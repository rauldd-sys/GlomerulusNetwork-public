#!/usr/bin/env python3
"""Topological comparison of the full-combo inferred solutions (M1 vs M2 x networks).

For each solution.bnet: genes, edges, connected components (clusters), constant /
single-literal / multi-input / multi-clause rules, self-loops, activations vs
inhibitions, max in-degree. Pure bnet parse (no NORDic). Writes a TSV + prints.
"""
import re
import sys
from pathlib import Path

POD = Path("/projects/mending/Raul/Sweep_Podocyte")
PEC = Path("/projects/mending/Raul/Sweep_PEC")
PODC = "GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.05_maxcl3_seed123456"
PECC = "PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.05_maxcl3_seed123456"
NETS = ["rawFDR005", "combatseq", "uqcombat"]
TOK = re.compile(r"[A-Za-z_][A-Za-z0-9_.]*")


def parse_bnet(path):
    rules = {}
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "," not in line:
            continue
        tgt, expr = line.split(",", 1)
        rules[tgt.strip()] = expr.strip()
    return rules


def regulators(expr):
    return {t for t in TOK.findall(expr) if t not in ("0", "1")}


def components(nodes, edges):
    parent = {n: n for n in nodes}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b in edges:
        parent[find(a)] = find(b)
    return len({find(n) for n in nodes})


def analyze(path):
    rules = parse_bnet(path)
    genes = set(rules)
    n = len(genes)
    const = single = multi_in = multi_clause = selfloop = 0
    edges = set()
    n_act = n_inh = 0
    max_indeg = 0
    for tgt, expr in rules.items():
        e = expr.strip()
        if e in ("0", "1"):
            const += 1
            continue
        regs = regulators(e)
        max_indeg = max(max_indeg, len(regs))
        if "|" in e:
            multi_clause += 1
        if "&" in e or "|" in e:
            multi_in += 1
        elif len(regs) == 1:
            single += 1
        if tgt in regs:
            selfloop += 1
        for r in regs:
            genes.add(r)
            edges.add((r, tgt))
        # sign tally (literal-level): count ! occurrences vs positive literals
        n_inh += len(re.findall(r"!\s*[A-Za-z_]", e))
        n_act += len(regs)  # approx positive = total regs; refine below
    n_act = sum(1 for _ in edges) - n_inh  # positive edges = total - inhibitions
    clusters = components(genes, edges)
    return dict(genes=n, all_nodes=len(genes), edges=len(edges), clusters=clusters,
                const=const, single=single, multi_in=multi_in,
                multi_clause=multi_clause, selfloop=selfloop,
                act=max(n_act, 0), inh=n_inh, max_indeg=max_indeg)


def main():
    rows = []
    for cell, base, combo in (("pod", POD, PODC), ("pec", PEC, PECC)):
        for method in ("bgcell", "nan"):
            for net in NETS:
                p = base / f"{cell}_methodcmp_{method}_{net}_signfix" / combo / "solution.bnet"
                if not p.exists():
                    continue
                m = analyze(p)
                m.update(cell=cell, method=method, net=net)
                rows.append(m)
    cols = ["cell", "method", "net", "genes", "edges", "clusters",
            "multi_in", "multi_clause", "single", "const", "selfloop",
            "max_indeg", "act", "inh"]
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else \
        Path("/projects/mending/Raul/GlomerulusNetwork/src/04_validation/results/topology_compare.tsv")
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")
    # pretty print
    hdr = f"{'cell':4s} {'method':7s} {'net':10s} {'genes':>6s} {'edges':>6s} {'clust':>6s} {'multiIn':>7s} {'multiCl':>7s} {'single':>6s} {'const':>6s} {'selfL':>5s} {'maxIn':>5s}"
    print(hdr); print("-" * len(hdr))
    for r in rows:
        print(f"{r['cell']:4s} {r['method']:7s} {r['net']:10s} {r['genes']:6d} {r['edges']:6d} "
              f"{r['clusters']:6d} {r['multi_in']:7d} {r['multi_clause']:7d} {r['single']:6d} "
              f"{r['const']:6d} {r['selfloop']:5d} {r['max_indeg']:5d}")
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
