#!/usr/bin/env python
"""HTCondor worker: validate ONE BONESIS solution of ONE candidate model and write a one-row TSV.
Reuses solution_boxplot.process_one (reconnect -> topology -> fold -> MaBoSS -> driven/lenient/nil).
Each job owns its own output file (no shared writes), so the run is fully parallel and resumable:
re-submitting skips solutions whose sol_<idx>.tsv already exists.

  <venv>/python condor_solbox_worker.py <label> <idx>
Run on execute nodes via /workspaces venv (has NORDic+maboss); all data paths are on /projects.
"""
import os, sys, re, glob, zipfile, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
from solution_boxplot import process_one, MODELS, VAL  # noqa: E402

GN = "/projects/mending/Raul/GlomerulusNetwork"
OUTBASE = f"{GN}/models/promising_cross_exp/solbox_condor"


def main():
    label, idx = sys.argv[1], int(sys.argv[2])
    m = next((x for x in MODELS if x["label"] == label), None)
    if m is None:
        print(f"unknown label {label}"); sys.exit(2)
    outdir = os.path.join(OUTBASE, label); os.makedirs(outdir, exist_ok=True)
    outp = os.path.join(outdir, f"sol_{idx}.tsv")
    if os.path.exists(outp) and os.path.getsize(outp) > 5:
        print(f"cached {label} {idx}"); return
    sols = {}
    for zp in sorted(glob.glob(m["dir"] + "/SOLUTIONS-*.zip")):
        with zipfile.ZipFile(zp) as zf:
            for nm in zf.namelist():
                if nm.endswith(".bnet"):
                    sols[nm] = zf.read(nm).decode()
    names = sorted(sols, key=lambda s: int(re.search(r"bn(\d+)", s).group(1)))
    if idx >= len(names):
        print(f"idx {idx} >= {len(names)} solutions; nothing to do"); return
    work = tempfile.mkdtemp(prefix=f"sbw_{label}_{idx}_")
    r = process_one(("validate", os.path.join(work, "s"), sols[names[idx]], VAL[m["cell"]]))
    if "error" in r:
        print("ERROR:", r["error"][:300]); sys.exit(1)
    r.update(label=label, cell=m["cell"], axis=m["axis"], sol_idx=idx)
    pd.DataFrame([r]).to_csv(outp, sep="\t", index=False)
    print(f"ok {label} {idx}  driven={r.get('driven_pass')} lenient={r.get('lenient')}")


if __name__ == "__main__":
    main()
