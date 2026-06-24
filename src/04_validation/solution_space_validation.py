#!/usr/bin/env python
"""solution_space_validation.py — characterize the 100-solution space per model.

For each (cell × pipeline) config: extract every bn_i from the SOLUTIONS zip and,
per solution, reconnect (drop isolated nodes) -> constant-fold (protect pert+readout)
-> MaBoSS (sample-count, fixed seed) -> score on a COMMON panel.

Committee-spec corrections baked in:
  * COMMON panel = experiments scorable by >=1 solution (UNION). Each solution scored
    on that panel; SKIP_MISSING_PERT/SKIP_NO_OUTPUTS -> FAIL (not silently dropped),
    AND reported as a 3rd 'not-applicable' (NA) category. Strict metric is primary.
  * passes split into perturbation-DRIVEN (pert gene shares a weakly-connected component
    with >=1 readout in that solution's reconnected graph) vs perturbation-INDEPENDENT
    (disconnected -> the readout sits at its default state; NOT called 'vacuous'/'null').
  * the selected (max-criterion) solution is matched to its bn_i by edge-set and reported
    as an empirical rank/percentile, never a one-sample p-value.
  * negative control: all-OFF baseline network on the same panel (the floor).
  * each solution processed in its OWN workdir (reconnect writes a fixed _connected path).

Outputs per config: <out>/<label>_per_solution.csv (one row/solution), <out>/<label>_per_exp.csv
(solution×experiment), and a combined plot written by the companion plotting block.

Usage (smoke test):
  GlomerulusNetwork/.venv/bin/python src/04_validation/solution_space_validation.py \
      --only PEC_raw --limit 3
Full run: drop --only/--limit (runs all 4 configs); parallelize with --workers.
"""
from __future__ import annotations
import argparse, glob, os, re, subprocess, sys, tempfile, zipfile
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np, pandas as pd, networkx as nx

THIS = os.path.dirname(os.path.abspath(__file__))
ROOT = "/projects/mending/Raul"
GN = f"{ROOT}/GlomerulusNetwork"
PYEXE = sys.executable  # run this script with GlomerulusNetwork/.venv/bin/python
sys.path.insert(0, "/import/bc_workspaces/biocomp/duran/NORDic/src")
from NORDic.UTILS.utils_grn import reconnect_network  # noqa: E402

POD_VAL = f"{GN}/data/podocyte_data/validation_data/Pert_genes_val_expanded.tsv"
PEC_VAL = f"{GN}/data/pec_data/validation_data/Pert_genes_val_PEC_expanded.tsv"

# 2x2: both pipelines on both cells, for cross-cell comparability.
CONFIGS = {
 "POD_raw":      dict(dir=f"{ROOT}/Sweep_Podocyte/signfix_matrix/pod_raw_spearman_perexp_FDR005_BINraw/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.02_maxcl3_seed123456", val=POD_VAL, cell="POD"),
 "POD_combatseq":dict(dir=f"{ROOT}/Sweep_Podocyte/signfix_matrix/pod_combatseq_spearman_perexp_FDR005_BINcombatseq/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456", val=POD_VAL, cell="POD"),
 "PEC_raw":      dict(dir=f"{ROOT}/Sweep_PEC/signfix_matrix/pec_raw_spearman_perexp_FDR005_BINraw/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.015_maxcl3_seed123456", val=PEC_VAL, cell="PEC"),
 "PEC_combatseq":dict(dir=f"{ROOT}/Sweep_PEC/signfix_matrix/pec_combatseq_spearman_perexp_FDR005_BINcombatseq/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.06_maxcl3_seed123456", val=PEC_VAL, cell="PEC"),
 # sign controls (raw-Spearman POD): signs-removed = DROP, signs-inverted = FLIP (when finalized)
 "POD_signs_removed": dict(dir=f"{ROOT}/Sweep_Podocyte/signfix_sign_sensitivity/DROP/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.02_maxcl3_seed123456", val=POD_VAL, cell="POD"),
 # all-zeta genuine standout: PEC raw-Spearman FDR005 x raw binarisation, zeta=0.01 (6/6 specific, 0 nil)
 "PEC_raw_z01": dict(dir=f"{ROOT}/Sweep_PEC/signfix_matrix/pec_raw_spearman_perexp_FDR005_BINraw/PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.01_maxcl3_seed123456", val=PEC_VAL, cell="PEC"),
}
SEED, SAMPLE, MAXT = 123456, 10000, 50


def edge_set(bnet_text):
    es = set()
    for line in bnet_text.splitlines():
        line = line.strip()
        if not line or "," not in line:
            continue
        t, rhs = line.split(",", 1); t = t.strip()
        if t in ("targets", "Gene"):
            continue
        for neg, r in re.findall(r"(!?)\s*([A-Za-z_][A-Za-z0-9_.]*)", rhs):
            if r in ("0", "1") or r == t:
                continue
            es.add((r, t, neg == "!"))
    return frozenset(es)


def parse_readouts(s):
    # res.tsv 'Readouts' is a python-dict repr: {'WT1': 1, 'PODXL': 0, ...}
    try:
        return {k: int(v) for k, v in re.findall(r"'([^']+)':\s*(\d+)", str(s))}
    except Exception:
        return {}


def components_of(bnet_path):
    G = nx.Graph()
    for line in open(bnet_path):
        line = line.strip()
        if not line or "," not in line:
            continue
        t, rhs = line.split(",", 1); t = t.strip()
        if t in ("targets", "Gene"):
            continue
        G.add_node(t)
        for r in re.findall(r"[A-Za-z_][A-Za-z0-9_.]*", rhs):
            if r not in ("0", "1") and r != t:
                G.add_edge(r, t)
    comp = {}
    for i, c in enumerate(nx.connected_components(G)):
        for n in c:
            comp[n] = i
    return comp


def process_one(args):
    """One solution: reconnect -> fold -> maboss -> per-experiment table."""
    soldir, bnet_text, val = args
    os.makedirs(soldir, exist_ok=True)
    raw = os.path.join(soldir, "network.bnet")
    with open(raw, "w") as f:
        f.write(bnet_text)
    try:
        conn = reconnect_network(raw)                      # writes network_connected.bnet
        folded = os.path.join(soldir, "folded.bnet")
        subprocess.run([PYEXE, f"{THIS}/constant_fold.py", "--bnet", conn, "--out", folded,
                        "--protect-tsv", val], check=True, capture_output=True)
        res = os.path.join(soldir, "res.tsv")
        subprocess.run([PYEXE, f"{THIS}/validate_bnet.py", "--engine", "maboss", "--bnet", folded,
                        "--validation", val, "--output", res, "--sample-count", str(SAMPLE),
                        "--max-time", str(MAXT), "--seed", str(SEED)], check=True, capture_output=True)
        df = pd.read_csv(res, sep="\t")
        comp = components_of(conn)                          # perturbation-driven on reconnected graph
        driven = []
        for _, r in df.iterrows():
            pg = str(r["Perturbation"]).split("=")[0]
            outs = list(parse_readouts(r["Readouts"]).keys())
            d = (pg in comp) and any(o in comp and comp[o] == comp[pg] for o in outs)
            driven.append(bool(d))
        df["driven"] = driven
        return df
    except subprocess.CalledProcessError as e:
        return pd.DataFrame([{"error": (e.stderr or b"").decode()[-300:]}])


def all_off_baseline(genes, val, workdir):
    os.makedirs(workdir, exist_ok=True)
    bn = os.path.join(workdir, "alloff.bnet")
    with open(bn, "w") as f:
        f.write("\n".join(f"{g}, 0" for g in genes))
    res = os.path.join(workdir, "res.tsv")
    subprocess.run([PYEXE, f"{THIS}/validate_bnet.py", "--engine", "maboss", "--bnet", bn,
                    "--validation", val, "--output", res, "--sample-count", str(SAMPLE),
                    "--max-time", str(MAXT), "--seed", str(SEED)], check=True, capture_output=True)
    return pd.read_csv(res, sep="\t")


def run_config(label, cfg, outdir, limit=None, workers=8):
    d, val = cfg["dir"], cfg["val"]
    zips = [z for z in sorted(glob.glob(d + "/SOLUTIONS-*.zip")) if z.endswith(".zip")]
    sols = {}
    for zp in zips:
        try:
            with zipfile.ZipFile(zp) as zf:
                for nm in zf.namelist():
                    if nm.endswith(".bnet"):
                        sols[nm] = zf.read(nm).decode()
        except zipfile.BadZipFile:
            print(f"  WARN partial/invalid zip skipped: {zp}")
    names = sorted(sols, key=lambda s: int(re.search(r"bn(\d+)", s).group(1)))
    if limit:
        names = names[:limit]
    print(f"[{label}] {len(names)} solutions")
    # selected (max-criterion) edge-set
    sel_es = None
    sb = os.path.join(d, "solution.bnet")
    if os.path.exists(sb):
        sel_es = edge_set(open(sb).read())

    work = tempfile.mkdtemp(prefix=f"ssv_{label}_")
    tasks = [(os.path.join(work, f"sol_{i}"), sols[nm], val) for i, nm in enumerate(names)]
    per_exp = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(process_one, t): i for i, t in enumerate(tasks)}
        for fut in as_completed(futs):
            i = futs[fut]; df = fut.result()
            if "error" in df.columns:
                print(f"  sol {i} ERROR: {df.iloc[0]['error'][:120]}"); continue
            df["sol_idx"] = i; df["sol_name"] = names[i]
            df["is_selected"] = (sel_es is not None and edge_set(sols[names[i]]) == sel_es)
            per_exp.append(df)
    PE = pd.concat(per_exp, ignore_index=True)
    os.makedirs(outdir, exist_ok=True)
    PE.to_csv(f"{outdir}/{label}_per_exp.csv", index=False)

    # COMMON panel = experiments scorable (Status != SKIP*) by >=1 solution
    PE["scorable"] = ~PE["Status"].astype(str).str.startswith("SKIP")
    common = sorted(PE.loc[PE.scorable, "Exp"].unique())
    PE["in_common"] = PE["Exp"].isin(common)
    # per-solution metrics on the common panel
    rows = []
    for i, g in PE.groupby("sol_idx"):
        gc = g[g.in_common]
        nrec = len(gc)
        strict_pass = (gc["Strict_Status"].astype(str) == "PASS").sum()
        na = (~gc["scorable"]).sum()                       # missing on common panel = NA (scored fail)
        driven_pass = ((gc["Strict_Status"].astype(str) == "PASS") & gc["driven"]).sum()
        rows.append(dict(sol_idx=i, is_selected=bool(g["is_selected"].iloc[0]),
                         n_common=nrec, strict_pass=strict_pass, strict_rate=strict_pass / max(nrec, 1),
                         na=na, driven_pass=driven_pass,
                         indep_pass=strict_pass - driven_pass))
    PS = pd.DataFrame(rows).sort_values("sol_idx")
    PS.to_csv(f"{outdir}/{label}_per_solution.csv", index=False)

    # all-off baseline floor: all pert+readout genes present but fixed to 0 (small net,
    # under the MaBoSS 1024-node cap; the conceptual floor = readouts at default OFF).
    val_genes = set()
    for _, r in PE.iterrows():
        val_genes.add(str(r["Perturbation"]).split("=")[0])
        val_genes.update(parse_readouts(r["Readouts"]).keys())
    val_genes = sorted(g for g in val_genes if g and g != "nan")
    floor = None
    if val_genes:
        ab = all_off_baseline(val_genes, val, os.path.join(work, "alloff"))
        ab = ab[ab["Exp"].isin(common)]
        floor = (ab["Strict_Status"].astype(str) == "PASS").sum() / max(len(ab), 1)

    sel = PS[PS.is_selected]
    pct = (PS.strict_rate < sel.strict_rate.iloc[0]).mean() if len(sel) else np.nan
    print(f"[{label}] common panel n={len(common)} | strict rate: median {PS.strict_rate.median():.2f} "
          f"IQR[{PS.strict_rate.quantile(.25):.2f},{PS.strict_rate.quantile(.75):.2f}] | "
          f"selected {sel.strict_rate.iloc[0]:.2f} (pctile {100*pct:.0f}) | all-off floor {floor} | "
          f"driven/total pass {PS.driven_pass.sum()}/{PS.strict_pass.sum()}")
    return PS, floor, common


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default=None, help="comma list of config keys")
    ap.add_argument("--limit", type=int, default=None, help="first N solutions (smoke test)")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--out", default=f"{GN}/figures/solution_space_validation")
    args = ap.parse_args()
    keys = args.only.split(",") if args.only else list(CONFIGS)
    for k in keys:
        run_config(k, CONFIGS[k], args.out, limit=args.limit, workers=args.workers)


if __name__ == "__main__":
    main()
