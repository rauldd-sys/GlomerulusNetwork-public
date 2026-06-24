#!/usr/bin/env python
"""Per-solution variables for the 100-solution space of each of 8 candidate models (4 POD + 4 PEC),
for one boxplot per variable with the models on the x-axis.

For every bn_i in each model's SOLUTIONS-100 zip:
  reconnect (drop isolated) -> topology (nodes, edges, components, giant, inhibition %)
  [validate mode] constant-fold (protect pert+readout) -> MaBoSS -> per-experiment res.tsv, then
    scorable / lenient / strict / nil(=Expected_Phenotype '<nil>') / directed_path / driven_pass / gene_pct
Driven uses the SAME definition as driven_score.py: a readout reachable from the perturbed gene by a
directed path AND the experiment passes (Status PASS).

  GlomerulusNetwork/.venv/bin/python solution_boxplot.py --mode topology            # fast, no MaBoSS
  GlomerulusNetwork/.venv/bin/python solution_boxplot.py --mode validate --workers 10
"""
from __future__ import annotations
import argparse, glob, json, os, re, subprocess, sys, tempfile, zipfile
from concurrent.futures import ProcessPoolExecutor, as_completed
import ast, networkx as nx, pandas as pd

THIS = os.path.dirname(os.path.abspath(__file__))
ROOT = "/projects/mending/Raul"; GN = f"{ROOT}/GlomerulusNetwork"
PYEXE = sys.executable
sys.path.insert(0, "/import/bc_workspaces/biocomp/duran/NORDic/src")
from NORDic.UTILS.utils_grn import reconnect_network  # noqa: E402
VAL = {"POD": f"{GN}/data/podocyte_data/validation_data/Pert_genes_val_expanded.tsv",
       "PEC": f"{GN}/data/pec_data/validation_data/Pert_genes_val_PEC_expanded.tsv"}
MODELS = json.load(open(f"{GN}/models/promising_cross_exp/SOLBOX_MODELS.json"))
SEED, SAMPLE, MAXT = 123456, 10000, 50
ID = re.compile(r"[A-Za-z_][A-Za-z0-9_.\-]*")


def parse_graph(path):
    """DiGraph (regulator->target) + signed edge set, from a bnet file."""
    G = nx.DiGraph(); neg = []
    for ln in open(path):
        ln = ln.strip()
        if "," not in ln or ln.startswith("#"):
            continue
        tgt, rule = ln.split(",", 1); tgt = tgt.strip()
        if tgt in ("targets", "Gene"):
            continue
        G.add_node(tgt)
        if rule.strip() in ("0", "1"):
            continue
        for m in re.finditer(r"(!?)\s*([A-Za-z_][A-Za-z0-9_.\-]*)", rule):
            r = m.group(2)
            if r in ("and", "or", "not", "0", "1") or r == tgt:
                continue
            G.add_edge(r, tgt); neg.append(m.group(1) == "!")
    return G, neg


def readouts(s):
    try:
        return list(ast.literal_eval(s).keys())
    except Exception:
        return []


def topo_row(G, neg):
    wcc = list(nx.weakly_connected_components(G))
    return dict(nodes=G.number_of_nodes(), edges=G.number_of_edges(),
                components=len(wcc), giant=max((len(c) for c in wcc), default=0),
                inhibition=round(100 * (sum(neg) / len(neg)) if neg else 0, 1))


def process_one(args):
    mode, soldir, bnet_text, val = args
    os.makedirs(soldir, exist_ok=True)
    raw = os.path.join(soldir, "network.bnet")
    with open(raw, "w") as f:
        f.write(bnet_text)
    try:
        conn = reconnect_network(raw)               # writes network_connected.bnet
        G, neg = parse_graph(conn)
        row = topo_row(G, neg)
        if mode == "topology":
            return row
        folded = os.path.join(soldir, "folded.bnet")
        subprocess.run([PYEXE, f"{THIS}/constant_fold.py", "--bnet", conn, "--out", folded,
                        "--protect-tsv", val], check=True, capture_output=True)
        res = os.path.join(soldir, "res.tsv")
        subprocess.run([PYEXE, f"{THIS}/validate_bnet.py", "--engine", "maboss", "--bnet", folded,
                        "--validation", val, "--output", res, "--sample-count", str(SAMPLE),
                        "--max-time", str(MAXT), "--seed", str(SEED)], check=True, capture_output=True)
        t = pd.read_csv(res, sep="\t")
        t = t[t.Status.isin(["PASS", "FAIL"])]
        desc = {}; sc = dp = dpp = 0
        for _, r in t.iterrows():
            pg = str(r["Perturbation"]).split("=")[0].split(",")[0].strip()
            outs = [o for o in readouts(r["Readouts"]) if o in G]
            if pg not in G or not outs:
                continue
            sc += 1
            if pg not in desc:
                desc[pg] = nx.descendants(G, pg)
            if any(o in desc[pg] for o in outs):
                dp += 1
                if r["Status"] == "PASS":
                    dpp += 1
        gc, gt = pd.to_numeric(t["Genes_Correct"], errors="coerce").sum(), pd.to_numeric(t["Genes_Total"], errors="coerce").sum()
        row.update(scorable=sc,
                   lenient=int((t["Status"] == "PASS").sum()),
                   strict=int((t["Strict_Status"] == "PASS").sum()),
                   nil=int(((t["Status"] == "PASS") & (t["Expected_Phenotype"].astype(str) == "<nil>")).sum()),
                   directed_path=dp, driven_pass=dpp,
                   gene_pct=round(100 * gc / gt, 1) if gt else 0.0)
        return row
    except subprocess.CalledProcessError as e:
        return {"error": (e.stderr or b"").decode()[-200:]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["topology", "validate"], required=True)
    ap.add_argument("--workers", type=int, default=10)
    ap.add_argument("--only", default=None, help="comma list of labels")
    ap.add_argument("--limit", type=int, default=0, help="first N solutions per model (smoke test)")
    a = ap.parse_args()
    keep = a.only.split(",") if a.only else None
    base = f"{GN}/models/promising_cross_exp"
    tag = "TOPOLOGY" if a.mode == "topology" else "VALIDATION"
    for m in MODELS:
        if keep and m["label"] not in keep:
            continue
        # per-model file -> resumable: a kill only loses the in-flight solutions, not whole models
        outp = f"{base}/SOLBOX_{tag}_{m['label']}.tsv"
        done = set()
        if os.path.exists(outp) and os.path.getsize(outp) > 5:
            try:
                done = set(pd.read_csv(outp, sep="\t").sol_idx)
            except Exception:
                done = set()
        sols = {}
        for zp in sorted(glob.glob(m["dir"] + "/SOLUTIONS-*.zip")):
            try:
                with zipfile.ZipFile(zp) as zf:
                    for nm in zf.namelist():
                        if nm.endswith(".bnet"):
                            sols[nm] = zf.read(nm).decode()
            except zipfile.BadZipFile:
                print(f"  WARN bad zip {zp}")
        names = sorted(sols, key=lambda s: int(re.search(r"bn(\d+)", s).group(1)))
        if a.limit:
            names = names[:a.limit]
        todo = [(i, nm) for i, nm in enumerate(names) if i not in done]
        if not todo:
            print(f"[{m['label']:20s}] {a.mode}: complete ({len(done)} cached)", flush=True)
            continue
        work = tempfile.mkdtemp(prefix=f"sb_{m['label']}_")
        ok = err = 0; header = not (os.path.exists(outp) and os.path.getsize(outp) > 5)
        with ProcessPoolExecutor(max_workers=a.workers) as ex, open(outp, "a") as fh:
            futs = {ex.submit(process_one, (a.mode, os.path.join(work, f"s{i}"), sols[nm], VAL[m["cell"]])): i
                    for i, nm in todo}
            for fut in as_completed(futs):
                i = futs[fut]; r = fut.result()
                if "error" in r:
                    err += 1; continue
                r.update(label=m["label"], cell=m["cell"], axis=m["axis"], sol_idx=i)
                pd.DataFrame([r]).to_csv(fh, sep="\t", header=header, index=False); fh.flush()
                header = False; ok += 1
        print(f"[{m['label']:20s}] {a.mode}: {ok} new ok / {err} err ({len(done)} cached)", flush=True)
    # concatenate per-model files into the combined table
    parts = [pd.read_csv(f, sep="\t") for f in sorted(glob.glob(f"{base}/SOLBOX_{tag}_*.tsv"))]
    if parts:
        df = pd.concat(parts, ignore_index=True)
        fp = f"{base}/SOLBOX_{tag}.tsv"
        df.to_csv(fp, sep="\t", index=False)
        print(f"wrote {fp}  ({len(df)} solution-rows across {len(parts)} models)", flush=True)


if __name__ == "__main__":
    main()
