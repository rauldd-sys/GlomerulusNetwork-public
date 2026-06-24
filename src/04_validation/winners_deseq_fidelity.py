#!/usr/bin/env python3
"""DESeq2 directional-recall (bin fidelity) of the winner models.

Binarization fidelity depends only on (binmode, zeta) — NOT the PKN — so each winner's
fidelity is a lookup in data/<cell>_data/binarization_validation/confusion_pipelines.csv:
    recall_dir = mean(recall_up, recall_down)   (fraction of DESeq2 DEGs whose up/down
                                                 call is recovered by the binarization)
Also reports kappa_w (chance-corrected agreement) and sign_flip_rate.

Winners (highest-solvable zeta selection; metric-maximizing within validated data):
  POD lenient: uqlog_pearson_pooled_FDR001 / uqlog / 0.035
  POD driven : uqcombat_spearman_perexp_FDR001 / raw / 0.020
  PEC lenient: raw_pearson_perexp_FDR001 / uqcombat / 0.025
  PEC driven : uqlog_pearson_pooled_FDR001 / uqcombat / 0.045
"""
import pandas as pd, numpy as np
GN="/projects/mending/Raul/GlomerulusNetwork"
CONF={"POD":f"{GN}/data/podocyte_data/binarization_validation/confusion_pipelines.csv",
      "PEC":f"{GN}/data/pec_data/binarization_validation/confusion_pipelines.csv"}
WIN=[("POD","lenient","uqlog_pearson_pooled_FDR001","uqlog",0.035),
     ("POD","driven", "uqcombat_spearman_perexp_FDR001","raw",0.020),
     ("PEC","lenient","raw_pearson_perexp_FDR001","uqcombat",0.025),
     ("PEC","driven", "uqlog_pearson_pooled_FDR001","uqcombat",0.045)]

conf={c:pd.read_csv(p) for c,p in CONF.items()}
for c in conf: conf[c]["recall_dir"]=conf[c][["recall_up","recall_down"]].mean(axis=1)

rows=[]
for cell,kind,pkn,bm,z in WIN:
    d=conf[cell]
    r=d[(d.pipeline==bm)&(np.isclose(d.zeta,z))]
    if not len(r):
        rows.append(dict(cell=cell,kind=kind,pkn=pkn,binmode=bm,zeta=z,recall_dir=np.nan)); continue
    ro=r.iloc[0]
    # how this binmode's fidelity at this zeta ranks vs the other binmodes at the same zeta
    same_z=d[np.isclose(d.zeta,z)].sort_values("recall_dir",ascending=False)
    rank=list(same_z.pipeline).index(bm)+1
    rows.append(dict(cell=cell,kind=kind,pkn=pkn,binmode=bm,zeta=z,
        recall_dir=round(ro.recall_dir,3),recall_up=round(ro.recall_up,3),
        recall_down=round(ro.recall_down,3),kappa_w=round(ro.kappa_w,3),
        sign_flip=round(ro.sign_flip_rate,3),n_scored=int(ro.n_scored),
        fidelity_rank_at_zeta=f"{rank}/{len(same_z)}"))

out=pd.DataFrame(rows)
print(out.to_string(index=False))
# context: median recall_dir across all (binmode,zeta) per cell
for cell in ["POD","PEC"]:
    d=conf[cell]
    print(f"\n{cell} context: recall_dir across all binmodes×zeta  median={d.recall_dir.median():.3f}  "
          f"max={d.recall_dir.max():.3f} (at {d.loc[d.recall_dir.idxmax(),'pipeline']}/"
          f"z{d.loc[d.recall_dir.idxmax(),'zeta']:g})")
out.to_csv(f"{GN}/models/promising_cross_exp/WINNERS_DESEQ_FIDELITY.tsv",sep="\t",index=False)
print(f"\nwrote {GN}/models/promising_cross_exp/WINNERS_DESEQ_FIDELITY.tsv")
