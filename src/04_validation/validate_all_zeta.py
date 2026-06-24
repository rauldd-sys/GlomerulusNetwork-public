#!/usr/bin/env python
"""Validate ALL solved bin-thresholds for the requested pipelines on connected/folded/MaBoSS.

Reuses the proven reconnect -> constant_fold -> validate_bnet(maboss) chain (same as
solution_space_validation.py and validate_model_matrix.py, so numbers are comparable to
VALIDATION_SUMMARY). Tally uses the exact signfix_validation_summary.metrics() definition.

Combos (PKN x binmode), all FDR005:
  P1  raw_spearman_perexp      x raw         P2  combatseq_spearman_perexp x combatseq
  P3  uqcombat_spearman_perexp x uq          V   uqcombat_pearson_pooled   x uq
  rawbin_UQperexp  uqcombat_spearman_perexp x raw   (raw-bin DESeq2-best binarization x UQ+log+ComBat net)
(raw-bin x uqcombat_spearman_pooled does NOT solve at any zeta -> omitted.)

Run: GlomerulusNetwork/.venv/bin/python validate_all_zeta.py --workers 8
"""
import os, sys, glob, re, shutil, subprocess, argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import pandas as pd

THIS = os.path.dirname(os.path.abspath(__file__))
ROOT = "/projects/mending/Raul"; GN = f"{ROOT}/GlomerulusNetwork"
PYEXE = sys.executable
sys.path.insert(0, "/import/bc_workspaces/biocomp/duran/NORDic/src")
from NORDic.UTILS.utils_grn import reconnect_network  # noqa: E402

POD_VAL = f"{GN}/data/podocyte_data/validation_data/Pert_genes_val_expanded.tsv"
PEC_VAL = f"{GN}/data/pec_data/validation_data/Pert_genes_val_PEC_expanded.tsv"
SEED, SAMPLE, MAXT = 123456, 10000, 50
COMBOS = {
 "POD": (f"{ROOT}/Sweep_Podocyte", POD_VAL, [
   ("raw_spearman_perexp_FDR005","raw","P1"),("combatseq_spearman_perexp_FDR005","combatseq","P2"),
   ("uqcombat_spearman_perexp_FDR005","uq","P3"),("uqcombat_pearson_pooled_FDR005","uq","V"),
   ("uqcombat_spearman_perexp_FDR005","raw","rawbin_UQperexp")]),
 "PEC": (f"{ROOT}/Sweep_PEC", PEC_VAL, [
   ("raw_spearman_perexp_FDR005","raw","P1"),("combatseq_spearman_perexp_FDR005","combatseq","P2"),
   ("uqcombat_spearman_perexp_FDR005","uq","P3"),("uqcombat_pearson_pooled_FDR005","uq","V"),
   ("uqcombat_spearman_perexp_FDR005","raw","rawbin_UQperexp")]),
}

def metrics(res):                                   # EXACT signfix_validation_summary definition
    t = pd.read_csv(res, sep="\t")
    scor = t[t.Status.isin(["PASS","FAIL"])]
    sp = scor[scor.Strict_Status == "PASS"]
    isnil = sp.Expected_Phenotype.astype(str).str.strip().isin(["<nil>","nan",""])
    gc = pd.to_numeric(scor.Genes_Correct, errors="coerce").sum()
    gt = pd.to_numeric(scor.Genes_Total, errors="coerce").sum()
    return dict(Scorable=len(scor), Lenient=int((scor.Status=="PASS").sum()), Strict=len(sp),
                Specific=int((~isnil).sum()), Nil=int(isnil.sum()),
                GenePct=(round(100*gc/gt) if gt else None))

def run_one(job):
    cell,label,pkn,bm,zeta,soldir,val = job
    wd = os.path.join(soldir, "zval_maboss"); os.makedirs(wd, exist_ok=True)
    raw = os.path.join(wd, "network.bnet"); shutil.copy(os.path.join(soldir,"solution.bnet"), raw)
    res = os.path.join(wd, "res.tsv")
    base = dict(cell=cell,label=label,pkn=pkn,binmode=bm,zeta=zeta)
    try:
        conn = reconnect_network(raw)
        folded = os.path.join(wd, "folded.bnet")
        subprocess.run([PYEXE,f"{THIS}/constant_fold.py","--bnet",conn,"--out",folded,"--protect-tsv",val],
                       check=True, capture_output=True)
        subprocess.run([PYEXE,f"{THIS}/validate_bnet.py","--engine","maboss","--bnet",folded,"--validation",val,
                        "--output",res,"--sample-count",str(SAMPLE),"--max-time",str(MAXT),"--seed",str(SEED)],
                       check=True, capture_output=True)
        base.update(metrics(res)); return base
    except subprocess.CalledProcessError as e:
        base["error"] = (e.stderr or b"").decode()[-200:]; return base

def build_jobs():
    J=[]
    for cell,(root,val,combos) in COMBOS.items():
        for pkn,bm,label in combos:
            for sb in glob.glob(f"{root}/signfix_matrix/{cell.lower()}_{pkn}_BIN{bm}/*/solution.bnet"):
                z=float(re.search(r'_bin([0-9.]+)_maxcl',sb).group(1))
                J.append((cell,label,pkn,bm,z,os.path.dirname(sb),val))
    return sorted(J, key=lambda j:(j[0],j[2],j[4]))

if __name__=="__main__":
    ap=argparse.ArgumentParser(); ap.add_argument("--workers",type=int,default=8); ap.add_argument("--limit",type=int,default=0)
    a=ap.parse_args()
    J=build_jobs()
    if a.limit: J=J[:a.limit]
    print(f"{len(J)} validations on {a.workers} workers",flush=True)
    rows=[]
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        futs={ex.submit(run_one,j):j for j in J}
        for f in as_completed(futs):
            r=f.result(); rows.append(r)
            tag=(f"Lenient={r.get('Lenient')}/{r.get('Scorable')} Spec={r.get('Specific')} Nil={r.get('Nil')}"
                 if 'Lenient' in r else f"ERR {r.get('error','')[:70]}")
            print(f"  {r['cell']} {r['label']:16} z={r['zeta']:<6} {tag}",flush=True)
    df=pd.DataFrame(rows)
    out=f"{GN}/models/promising_cross_exp/ALLZETA_VALIDATION.tsv"
    df.sort_values(["cell","Lenient"],ascending=[True,False]).to_csv(out,sep="\t",index=False)
    print("wrote",out,flush=True)
