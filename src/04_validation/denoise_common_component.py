"""Denoise the MaBoSS/folded validation comparison of the top-N models.

Primary metric = connected/folded/res_maboss.tsv (async engine).
Two denoisers, both removing the "different denominator" confound:

  (1) COMMON SCORABLE SET  — experiments testable (Status in PASS/FAIL) in ALL top-N
      nets. Every net is scored on this identical denominator -> Lenient passes compare
      directly. (the user's first clause)

  (2) SAME-COMPONENT refinement — within the FOLDED net, is the perturbed gene in the
      same connected component as >=1 tested readout (i.e. the perturbation can actually
      reach a readout)? Reports how many scorable tests are structurally non-vacuous,
      and the common such set across top-N.

Ranking is MaBoSS/folded Lenient -> Gene%. Run: python denoise_common_component.py [pec|pod]
"""
import os, re, sys, ast
import pandas as pd
sys.path.insert(0, "/projects/mending/Raul/GlomerulusNetwork/src/04_validation")
from signfix_validation_summary import metrics

CELL = sys.argv[1] if len(sys.argv) > 1 else "pec"
SELS = {"pec": "/projects/mending/Raul/Sweep_PEC/signfix_matrix/SELECTED_pec.tsv",
        "pod": "/projects/mending/Raul/Sweep_Podocyte/signfix_matrix/SELECTED_pod.tsv"}
TOKEN = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")


def components(bnet):
    parent = {}
    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb: parent[ra] = rb
    for ln in open(bnet, errors="ignore"):
        ln = ln.strip()
        if "," not in ln: continue
        tgt, formula = ln.split(",", 1); tgt = tgt.strip()
        if not tgt or tgt.lower() in ("targets", "target"): continue
        find(tgt)
        for tok in TOKEN.findall(formula):
            if tok in ("0", "1"): continue
            union(tok, tgt)
    return {n: find(n) for n in list(parent)}


def parse_exp(row):
    perts = [p.split("=")[0].strip() for p in str(row.Perturbation).split(",") if "=" in str(p)]
    try:
        reads = list(ast.literal_eval(row.Readouts).keys())
    except Exception:
        reads = re.findall(r"'([^']+)'", str(row.Readouts))
    skipped = [g.strip() for g in str(getattr(row, "Skipped_NaN", "") or "").split(",") if g.strip()]
    return perts, [g for g in reads if g not in skipped]


def model_table(d):
    res = f"{d}/validation/connected/folded/res_maboss.tsv"
    # Reachability is read from the CONNECTED UNFOLDED network (solution_connected.bnet):
    # folding only summarizes dynamics (topology-destroying), and the full solution has
    # many straggler nodes -> use the connected network's functional (bnet) topology.
    bnet = f"{d}/solution_connected.bnet"
    if not (os.path.exists(res) and os.path.exists(bnet)):
        return None
    comp = components(bnet)
    out = {}
    for r in pd.read_csv(res, sep="\t").itertuples():
        status = str(r.Status)
        perts, tested = parse_exp(r)
        ppert = [g for g in perts if g in comp]
        pcomps = {comp[g] for g in ppert}
        samecomp = bool(ppert) and any(comp[g] in pcomps for g in tested if g in comp)
        out[int(r.Exp)] = dict(scorable=status in ("PASS", "FAIL"),
                               samecomp=samecomp, passed=status == "PASS")
    return out


def isect(mts, key):
    s = None
    for mt in mts:
        cur = {e for e, v in mt.items() if v[key]}
        s = cur if s is None else (s & cur)
    return s or set()


def main():
    sel = pd.read_csv(SELS[CELL], sep="\t")
    rows = []
    for r in sel.itertuples():
        res = f"{r.model_dir}/validation/connected/folded/res_maboss.tsv"
        if not os.path.exists(res):
            continue
        m = metrics(res)
        rows.append((r.pkn, r.binmode, r.zeta, r.model_dir, m["Scorable"], m["Lenient"], m["Gene%"]))
    df = pd.DataFrame(rows, columns=["pkn", "binmode", "zeta", "model_dir",
                                     "Scorable", "Lenient", "GenePct"])
    df = df.sort_values(["Lenient", "GenePct"], ascending=False).reset_index(drop=True)
    tabs = {d: model_table(d) for d in df.model_dir}

    # per-model structural-validity diagnostic
    diag = []
    for r in df.itertuples():
        mt = tabs[r.model_dir]
        sc = [e for e, v in mt.items() if v["scorable"]]
        comp_ok = [e for e in sc if mt[e]["samecomp"]]
        comp_pass = [e for e in comp_ok if mt[e]["passed"]]
        diag.append((r.pkn, r.binmode, r.zeta, len(sc), r.Lenient, len(comp_ok), len(comp_pass)))
    dd = pd.DataFrame(diag, columns=["pkn", "binmode", "zeta", "Scorable", "Lenient",
                                     "SameComp", "SameComp&Pass"])
    print(f"### {CELL.upper()} — MaBoSS/folded, ranked Lenient→Gene%  (n={len(df)})")
    print("   (SameComp = scorable experiments where pert reaches a readout in the CONNECTED net;")
    print("    SameComp&Pass = of those, how many pass)\n")
    print(dd.head(12).to_string(index=False))

    for N in (10, 5, 3):
        top = df.head(N)
        mts = [tabs[d] for d in top.model_dir]
        cs = isect(mts, "scorable")                                   # common scorable
        csc = {e for e in cs if all(tabs[d][e]["samecomp"] for d in top.model_dir)}  # +same-comp
        print(f"\n{'='*72}\nTOP {N}  |  common scorable = {len(cs)}  |  "
              f"common scorable & same-component = {len(csc)}\n{'='*72}")
        res = []
        for r in top.itertuples():
            mt = tabs[r.model_dir]
            p_cs = sum(mt[e]["passed"] for e in cs)
            p_csc = sum(mt[e]["passed"] for e in csc)
            res.append((r.pkn, r.binmode, r.zeta, r.Lenient,
                        p_cs, round(100 * p_cs / len(cs)) if cs else 0,
                        p_csc, r.GenePct))
        rr = pd.DataFrame(res, columns=["pkn", "binmode", "zeta", "Lenient_raw",
                                        f"pass/{len(cs)}common", "rate%",
                                        f"pass/{len(csc)}cmp", "GenePct"])
        print(rr.sort_values([f"pass/{len(cs)}common", "GenePct"], ascending=False).to_string(index=False))


if __name__ == "__main__":
    main()
