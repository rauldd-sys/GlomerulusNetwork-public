#!/usr/bin/env python
"""Validate the FULL solved grid for a cell (every PKN x binmode x zeta with a solution.bnet that is not
yet validated), so the driven score's 'anywhere' coverage is complete. reconnect -> constant_fold ->
validate_bnet(maboss) into <model>/zval_maboss/, same chain as validate_all_zeta. Parallel.
  GlomerulusNetwork/.venv/bin/python validate_full_grid.py --cell pod --workers 12
"""
import os, sys, glob, re, shutil, subprocess, argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import pandas as pd
THIS=os.path.dirname(os.path.abspath(__file__)); ROOT="/projects/mending/Raul"; GN=f"{ROOT}/GlomerulusNetwork"
PYEXE=sys.executable
sys.path.insert(0,"/import/bc_workspaces/biocomp/duran/NORDic/src")
from NORDic.UTILS.utils_grn import reconnect_network  # noqa
VAL={"pod":f"{GN}/data/podocyte_data/validation_data/Pert_genes_val_expanded.tsv",
     "pec":f"{GN}/data/pec_data/validation_data/Pert_genes_val_PEC_expanded.tsv"}
ROOTS={"pod":f"{ROOT}/Sweep_Podocyte","pec":f"{ROOT}/Sweep_PEC"}
SEED,SAMPLE,MAXT=123456,10000,50
def run_one(job):
    soldir,val=job
    wd=os.path.join(soldir,"zval_maboss"); os.makedirs(wd,exist_ok=True)
    raw=os.path.join(wd,"network.bnet"); shutil.copy(os.path.join(soldir,"solution.bnet"),raw)
    res=os.path.join(wd,"res.tsv")
    try:
        conn=reconnect_network(raw)
        folded=os.path.join(wd,"folded.bnet")
        subprocess.run([PYEXE,f"{THIS}/constant_fold.py","--bnet",conn,"--out",folded,"--protect-tsv",val],check=True,capture_output=True)
        subprocess.run([PYEXE,f"{THIS}/validate_bnet.py","--engine","maboss","--bnet",folded,"--validation",val,
                        "--output",res,"--sample-count",str(SAMPLE),"--max-time",str(MAXT),"--seed",str(SEED)],check=True,capture_output=True)
        return (soldir,"ok")
    except subprocess.CalledProcessError as e:
        return (soldir,"ERR "+(e.stderr or b"").decode()[-120:])
if __name__=="__main__":
    ap=argparse.ArgumentParser(); ap.add_argument("--cell",required=True); ap.add_argument("--workers",type=int,default=12); ap.add_argument("--limit",type=int,default=0)
    a=ap.parse_args(); val=VAL[a.cell]
    jobs=[]
    for sb in glob.glob(f"{ROOTS[a.cell]}/signfix_matrix/*/*/solution.bnet"):
        d=os.path.dirname(sb)
        if os.path.exists(f"{d}/zval_maboss/res.tsv"): continue   # already done by validate_all_zeta
        jobs.append((d,val))
    if a.limit: jobs=jobs[:a.limit]
    print(f"{a.cell}: {len(jobs)} configs to validate on {a.workers} workers",flush=True)
    ok=err=0
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        futs={ex.submit(run_one,j):j for j in jobs}
        for i,f in enumerate(as_completed(futs),1):
            d,st=f.result()
            if st=="ok": ok+=1
            else: err+=1; print(f"  ERR {d.split('signfix_matrix/')[-1][:60]}: {st[:80]}",flush=True)
            if i%25==0: print(f"  [{i}/{len(jobs)}] ok={ok} err={err}",flush=True)
    print(f"DONE {a.cell}: ok={ok} err={err}",flush=True)
