#!/usr/bin/env python3
"""Top-3 models compared on a COMMON experiment set.

Raw lenient/scorable is confounded: each model has a different scorable set (gene coverage
differs). To compare fairly, within a group of 3 models we intersect their scorable
experiments (Status in {PASS,FAIL}, keyed by Perturbation) and recompute
    lenient_shared = passes-on-shared / |shared experiments|.

Groups:
  PEC  - top 3 by lenient        (driven uninformative for PEC: max driven = 1)
  POD  - top 3 by lenient
  POD  - top 3 by DRIVEN, but RANKED ON lenient over their shared experiments
"""
import pandas as pd, numpy as np
GN="/projects/mending/Raul/GlomerulusNetwork"
VS={"POD":"/projects/mending/Raul/Sweep_Podocyte/signfix_matrix/VALIDATION_SUMMARY_pod.tsv",
    "PEC":"/projects/mending/Raul/Sweep_PEC/signfix_matrix/VALIDATION_SUMMARY_pec.tsv"}
SEL={"POD":"/projects/mending/Raul/Sweep_Podocyte/signfix_matrix/SELECTED_pod.tsv",
     "PEC":"/projects/mending/Raul/Sweep_PEC/signfix_matrix/SELECTED_pec.tsv"}
ds=pd.read_csv(f"{GN}/models/promising_cross_exp/DRIVEN_SCORE.tsv",sep="\t")

def lenient_tbl(cell):
    v=pd.read_csv(VS[cell],sep="\t")
    v=v[(v.variant=="connected")&(v.fold=="folded")&(v.engine=="maboss")].copy()
    v["lenient_frac"]=v.Lenient/v.Scorable
    sel=pd.read_csv(SEL[cell],sep="\t")[["pkn","binmode","model_dir"]]
    return v.merge(sel,on=["pkn","binmode"],how="left")

def driven_tbl(cell):
    d=ds[ds.cell==cell].copy()
    sel=pd.read_csv(SEL[cell],sep="\t")[["pkn","binmode","model_dir"]]
    return d.merge(sel,on=["pkn","binmode"],how="left")

def scorable_map(model_dir):
    """{Perturbation: bool_pass} over scorable (PASS/FAIL) experiments."""
    t=pd.read_csv(f"{model_dir}/validation/connected/folded/res_maboss.tsv",sep="\t")
    t=t[t.Status.isin(["PASS","FAIL"])]
    return {str(r.Perturbation): (r.Status=="PASS") for _,r in t.iterrows()}

def compare(group_df, label):
    rows=[scorable_map(r.model_dir) for _,r in group_df.iterrows()]
    shared=set.intersection(*[set(m) for m in rows]) if rows else set()
    print(f"\n========== {label} ==========")
    print(f"shared scorable experiments across the 3: {len(shared)}")
    print(f"  {sorted(shared)}")
    out=[]
    for (_,r),m in zip(group_df.iterrows(),rows):
        name=f"{r.pkn}/{r.binmode}/z{r.zeta:g}"
        own_len=r.get("lenient_frac",np.nan)
        own_str=f"{int(r.Lenient)}/{int(r.Scorable)}={own_len:.3f}" if "Lenient" in r else \
                f"driven {int(r.driven_pass)}/{int(r.scorable)}={r.yield_:.3f}"
        npass=sum(m[e] for e in shared)
        sh=npass/len(shared) if shared else np.nan
        out.append((name,own_str,npass,len(shared),sh))
    res=pd.DataFrame(out,columns=["model","original","pass_shared","n_shared","lenient_shared"])
    res=res.sort_values("lenient_shared",ascending=False).reset_index(drop=True)
    print(res.to_string(index=False))
    w=res.iloc[0]
    print(f"  >>> WINNER on comparable experiments: {w.model}  "
          f"({int(w.pass_shared)}/{int(w.n_shared)} = {w.lenient_shared:.3f})")
    return res, shared, rows, group_df

# PEC top-3 lenient
pl=lenient_tbl("PEC").sort_values(["lenient_frac","Lenient"],ascending=False).head(3)
compare(pl,"PEC - top 3 by lenient (compared on shared experiments)")

# POD top-3 lenient
ql=lenient_tbl("POD").sort_values(["lenient_frac","Lenient"],ascending=False).head(3)
compare(ql,"POD - top 3 by lenient (compared on shared experiments)")

# POD top-3 driven, ranked on lenient-over-shared
qd=driven_tbl("POD").sort_values(["yield_","driven_pass"],ascending=False).head(3)
compare(qd,"POD - top 3 by DRIVEN, ranked on LENIENT over shared experiments")
