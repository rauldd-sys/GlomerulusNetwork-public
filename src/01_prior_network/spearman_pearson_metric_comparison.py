#!/usr/bin/env python3
"""
Spearman-vs-Pearson metric comparison (canonical, committed version).

This formalizes the computation that produced the metric-comparison numbers reported in the
inference/validation write-up (originally run ad-hoc inside an analysis workflow; this is the
reproducible, repo-committed source). It answers, directly, whether the choice of correlation
metric for the PKN prior (Spearman vs Pearson) matters, in two ways:

  PART A  edge overlap between the two priors  -- a network-structure comparison
          edge = directed, signed tuple (A, B, sign); reports Jaccard, sign-agreement on shared
          directed pairs, node Jaccard, and self-loop counts. Two flavours:
            * metric-isolated  : same normalization + mode, ONLY Spearman vs Pearson differs
            * carried-vs-V      : the carried Spearman prior vs the Vandenbon UQ+ComBat pooled-Pearson
                                  prior (CONFOUNDED -- metric + normalization + pooling all differ)

  PART B  validation pass-rate by metric -- a downstream-outcome comparison
          paired across the per-PKN validation summary, matched on
          (norm, mode, fdr, binmode, zeta, variant, fold, engine), differing ONLY in metric;
          reports paired mean/median difference and Wilcoxon signed-rank for BOTH the lenient
          (dominant) and strict pass rate. The write-up reports the LENIENT figures.

Note (sign-resolution caveat): the signed edge in the PKN tsv is the data-resolved sign; see the
PKN sign-resolution notes. The unsigned Jaccard in compare_pkns.py is a different (sign-agnostic)
quantity; this script uses the SIGNED edge as the unit, which is the relevant one for the prior.

Deps: pandas (required), scipy (optional, for the Wilcoxon p-value).
Usage: python spearman_pearson_metric_comparison.py [--json]
"""
import os
import sys
import json
import pandas as pd
import numpy as np

try:
    from scipy.stats import wilcoxon
    HAVE_SCIPY = True
except Exception:
    HAVE_SCIPY = False

ROOT = "/projects/mending/Raul"
PKN_DIRS = {
    "pod": os.path.join(ROOT, "GlomerulusNetwork/data/podocyte_data/pkn_sweep"),
    "pec": os.path.join(ROOT, "GlomerulusNetwork/data/pec_data/pkn_sweep"),
}
VAL_FILES = {
    "pod": os.path.join(ROOT, "Sweep_Podocyte/signfix_matrix/VALIDATION_SUMMARY_pod.tsv"),
    "pec": os.path.join(ROOT, "Sweep_PEC/signfix_matrix/VALIDATION_SUMMARY_pec.tsv"),
}

# ------------------------------------------------------------------ PART A: edge overlap
def _load_pkn(cell, norm, metric, mode, fdr="FDR005"):
    p = os.path.join(PKN_DIRS[cell], f"pkn_{cell}_{norm}_{metric}_{mode}_{fdr}.tsv")
    return pd.read_csv(p, sep="\t", dtype={"preferredName_A": str, "preferredName_B": str})


def _summarize(df):
    signed, pair_signs, nodes, selfloops = set(), {}, set(), 0
    for a, b, s in zip(df["preferredName_A"], df["preferredName_B"], df["sign"]):
        signed.add((a, b, int(s)))
        pair_signs.setdefault((a, b), set()).add(int(s))
        nodes.add(a); nodes.add(b)
        selfloops += (a == b)
    return dict(signed=signed, pair_signs=pair_signs, nodes=nodes, selfloops=selfloops, nrows=len(df))


def _compare_edges(cell, label, A_spec, B_spec, isolated, note):
    A = _summarize(_load_pkn(cell, *A_spec))
    B = _summarize(_load_pkn(cell, *B_spec))
    inter, union = A["signed"] & B["signed"], A["signed"] | B["signed"]
    shared_pairs = set(A["pair_signs"]) & set(B["pair_signs"])
    sign_agree = sum(A["pair_signs"][p] == B["pair_signs"][p] for p in shared_pairs)
    n_inter, n_union = A["nodes"] & B["nodes"], A["nodes"] | B["nodes"]
    return {
        "cell": cell, "label": label, "metric_isolated": isolated,
        "edgesA": A["nrows"], "edgesB": B["nrows"],
        "intersection": len(inter), "union": len(union),
        "jaccard": round(len(inter) / len(union), 6) if union else 0.0,
        "shared_pairs_ignsign": len(shared_pairs),
        "sign_agreement_pct": round(100.0 * sign_agree / len(shared_pairs), 4) if shared_pairs else 0.0,
        "node_jaccard": round(len(n_inter) / len(n_union), 6) if n_union else 0.0,
        "self_loops_A": A["selfloops"], "self_loops_B": B["selfloops"], "notes": note,
    }


# spec = (norm, metric, mode)
EDGE_COMPARISONS = [
    ("raw/perexp",       ("raw", "spearman", "perexp"),  ("raw", "pearson", "perexp"),  True),
    ("combatseq/perexp", ("combatseq", "spearman", "perexp"), ("combatseq", "pearson", "perexp"), True),
    ("uqcombat/perexp",  ("uqcombat", "spearman", "perexp"), ("uqcombat", "pearson", "perexp"), True),
    ("uqcombat/pooled (V-normalization)", ("uqcombat", "spearman", "pooled"), ("uqcombat", "pearson", "pooled"), True),
    ("carried-Spearman vs V(pooled-Pearson)", ("raw", "spearman", "perexp"), ("uqcombat", "pearson", "pooled"), False),
]
ISO = "Metric-isolated: same normalization+mode; ONLY Spearman vs Pearson differs."
CONF = "CONFOUNDED: metric + normalization (raw vs UQ+ComBat) + pooling (perexp vs pooled) all differ."


def edge_overlap():
    out = []
    for cell in ("pod", "pec"):
        for label, A_spec, B_spec, iso in EDGE_COMPARISONS:
            out.append(_compare_edges(cell, label, A_spec, B_spec, iso, ISO if iso else CONF))
    return out


# ------------------------------------------------------------------ PART B: pass-rate by metric
PAIRABLE_NORMS = {"raw", "combatseq", "uqcombat"}
KEY = ["norm", "mode", "fdr", "binmode", "zeta", "variant", "fold", "engine"]


def _parse_pkn(pkn):
    parts = pkn.split("_")
    idx = next((i for i, p in enumerate(parts) if p in ("spearman", "pearson")), None)
    if idx is None:
        return None
    rest = parts[idx + 1:]
    return "_".join(parts[:idx]), parts[idx], (rest[0] if rest else ""), (rest[1] if len(rest) > 1 else "")


def passrate_by_metric(cell, path):
    df = pd.read_csv(path, sep="\t")
    parsed = df["pkn"].apply(_parse_pkn)
    df = df[parsed.notna()].copy()
    parsed = parsed[parsed.notna()]
    df["norm"], df["metric"], df["mode"], df["fdr"] = (
        parsed.apply(lambda t: t[0]), parsed.apply(lambda t: t[1]),
        parsed.apply(lambda t: t[2]), parsed.apply(lambda t: t[3]))
    for c in ("Scorable", "Lenient", "Strict"):
        df[c] = pd.to_numeric(df[c], errors="coerce")

    pearson_only = sorted(set(df["norm"].unique()) - PAIRABLE_NORMS)
    dfp = df[df["norm"].isin(PAIRABLE_NORMS)]

    diff_strict, diff_dom, sp_s, pe_s, sp_d, pe_d = [], [], [], [], [], []
    for _, g in dfp.groupby(KEY, dropna=False):
        sp, pe = g[g.metric == "spearman"], g[g.metric == "pearson"]
        if len(sp) == 1 and len(pe) == 1:
            s, p = sp.iloc[0], pe.iloc[0]
            if s["Scorable"] > 0 and p["Scorable"] > 0:
                sps, pes = s["Strict"] / s["Scorable"], p["Strict"] / p["Scorable"]
                spd, ped = s["Lenient"] / s["Scorable"], p["Lenient"] / p["Scorable"]
                sp_s.append(sps); pe_s.append(pes); sp_d.append(spd); pe_d.append(ped)
                diff_strict.append(sps - pes); diff_dom.append(spd - ped)

    def _wilcoxon_p(diffs):
        if not diffs:
            return "n/a"
        if not HAVE_SCIPY:
            return "scipy unavailable"
        if not any(d != 0 for d in diffs):
            return "n/a (all diffs zero)"
        try:
            return f"{wilcoxon(np.array(diffs)).pvalue:.4g}"
        except Exception as e:
            return f"skipped ({e})"

    # NB: the write-up reports the LENIENT (dominant) Wilcoxon p; strict is kept for reference.
    wp = _wilcoxon_p(diff_strict)
    wp_dom = _wilcoxon_p(diff_dom)
    mean = lambda x: float(np.mean(x)) if x else float("nan")
    return {
        "cell": cell, "n_pairs": len(diff_strict), "pearson_only_norms_excluded": pearson_only,
        "mean_sp_strict": mean(sp_s), "mean_pe_strict": mean(pe_s),
        "paired_mean_diff_strict": mean(diff_strict),
        "paired_median_diff_strict": float(np.median(diff_strict)) if diff_strict else float("nan"),
        "mean_sp_dominant": mean(sp_d), "mean_pe_dominant": mean(pe_d),
        "paired_mean_diff_dominant": mean(diff_dom),
        "paired_median_diff_dominant": float(np.median(diff_dom)) if diff_dom else float("nan"),
        "wilcoxon_p_strict": wp, "wilcoxon_p_dominant": wp_dom,
    }


def main():
    as_json = "--json" in sys.argv
    edges = edge_overlap()
    passes = {cell: passrate_by_metric(cell, p) for cell, p in VAL_FILES.items()}
    if as_json:
        print(json.dumps({"edge_overlap": edges, "passrate_by_metric": passes}, indent=2))
        return
    print("=" * 78)
    print("PART A — edge overlap (signed directed edges; FDR005 priors)")
    print("=" * 78)
    print(f"{'cell':4} {'comparison':38} {'iso':4} {'edgesA':>7} {'edgesB':>7} {'Jacc':>6} {'sign%':>6}")
    for r in edges:
        print(f"{r['cell']:4} {r['label'][:38]:38} {str(r['metric_isolated'])[:4]:4} "
              f"{r['edgesA']:>7} {r['edgesB']:>7} {r['jaccard']:>6.3f} {r['sign_agreement_pct']:>6.1f}")
    print("\n" + "=" * 78)
    print("PART B — validation pass-rate by metric (paired; spearman - pearson)")
    print("=" * 78)
    for cell, r in passes.items():
        print(f"{cell.upper()}: n_pairs={r['n_pairs']}  (diff = spearman - pearson, pass-rate fraction)")
        print(f"      LENIENT (dominant; reported in write-up): "
              f"sp={r['mean_sp_dominant']:.3f} pe={r['mean_pe_dominant']:.3f} "
              f"diff={r['paired_mean_diff_dominant']:+.3f} (median {r['paired_median_diff_dominant']:+.3f}) "
              f"Wilcoxon p={r['wilcoxon_p_dominant']}")
        print(f"      STRICT (reference):                        "
              f"sp={r['mean_sp_strict']:.3f} pe={r['mean_pe_strict']:.3f} "
              f"diff={r['paired_mean_diff_strict']:+.3f} (median {r['paired_median_diff_strict']:+.3f}) "
              f"Wilcoxon p={r['wilcoxon_p_strict']}")
        print(f"      pearson-only norms excluded from pairing: {r['pearson_only_norms_excluded']}")


if __name__ == "__main__":
    main()
