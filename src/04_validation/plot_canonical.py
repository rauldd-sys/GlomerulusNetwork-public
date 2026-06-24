#!/usr/bin/env python
"""plot_canonical.py — per-experiment trajectory PNGs for the canonical cell.

For every promising model, runs each requested engine on the cached connected/folded
network with --plot-dir, writing exp_NN_<pert>.png into
<model>/validation/connected/folded/plots_<engine>/. Folded == unfolded by
construction, so this one cell per model is the meaningful plot set. The folded net
is small, so MPBN here is OOM-safe (unlike MPBN on the unfolded full network).

  plot_canonical.py                 # both engines (skips an engine already plotted)
  plot_canonical.py --engines mpbn  # just MPBN
"""
import argparse, os, glob, subprocess
from concurrent.futures import ThreadPoolExecutor

ROOT = "/projects/mending/Raul/GlomerulusNetwork"
PY = f"{ROOT}/.venv/bin/python"
VPOD = f"{ROOT}/data/podocyte_data/validation_data/Pert_genes_val_expanded.tsv"
VPEC = f"{ROOT}/data/pec_data/validation_data/Pert_genes_val_PEC_expanded.tsv"
MAXP = 4
SAMPLES = {"maboss": 10000, "mpbn": 1000}


def job(args):
    d, engine = args
    m = os.path.basename(d.rstrip("/"))
    cf = f"{d}validation/_folded/conn_folded.bnet"
    if not os.path.exists(cf):
        return f"SKIP {m} [{engine}] (folded net not ready)"
    pd = f"{d}validation/connected/folded/plots_{engine}"
    if glob.glob(f"{pd}/*.png"):
        return f"HAVE {m} [{engine}] ({len(glob.glob(f'{pd}/*.png'))} pngs, skipped)"
    v = VPEC if m.upper().startswith("PEC") else VPOD
    cmd = [PY, f"{ROOT}/src/04_validation/validate_bnet.py", "--engine", engine,
           "--bnet", cf, "--validation", v, "--output", f"/tmp/plotres_{m}_{engine}.tsv",
           "--plot-dir", pd, "--sample-count", str(SAMPLES[engine]), "--threads", "4"]
    r = subprocess.run(cmd, capture_output=True, text=True)
    n = len(glob.glob(f"{pd}/*.png"))
    tail = "" if r.returncode == 0 else "  " + (r.stderr.strip().splitlines() or [""])[-1]
    return f"{'OK  ' if r.returncode == 0 else 'FAIL'} {m} [{engine}] ({n} pngs){tail}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--engines", nargs="+", default=["maboss", "mpbn"])
    a = ap.parse_args()
    dirs = sorted(glob.glob(f"{ROOT}/models/promising_runs/*/"))
    tasks = [(d, e) for d in dirs for e in a.engines]
    with ThreadPoolExecutor(max_workers=MAXP) as ex:
        for res in ex.map(job, tasks):
            print(res, flush=True)
    print("=== PLOT PASS DONE ===")


if __name__ == "__main__":
    main()
