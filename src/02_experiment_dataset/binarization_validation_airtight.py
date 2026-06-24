#!/usr/bin/env python
"""Airtight TN/FP: NORDic state-change vs DESeq2, using the TESTED universe.

The binarized DESeq2 files conflate "tested-but-not-significant" with
"filtered-out" (both look like not-DE). The full results carry `padj`: padj==NA
== DESeq2 filtered/untested -> those genes are EXCLUDED from FP/TN (DESeq2 makes
no claim), instead of being miscounted as true negatives. So precision and the
false-positive rate get honest denominators, and NORDic state-changes on
untested genes go in a separate "unknown" bucket.

Needs the full-results tables exported from the EXISTING pipeline
([[feedback_reuse_deseq_pipeline]]):
  data/podocyte_data/deseq2_results/<EXP>_DESeq2_full_results.csv
  columns: Gene, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj, Binarized
The `Gene` column MUST hold gene SYMBOLS (an early export wrote 1..N row indices
-> re-export with symbols). This script asserts that and errors helpfully.

Reuses the binarization machinery from binarization_validation_sweep.py.

  /projects/mending/Raul/GlomerulusNetwork/.venv/bin/python \
      src/02_experiment_dataset/binarization_validation_airtight.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

REPO = Path("/projects/mending/Raul/GlomerulusNetwork")
sys.path.insert(0, str(REPO / "src"))
sys.path.insert(0, str(REPO / "src" / "02_experiment_dataset"))
from binarization_validation_sweep import (                      # noqa: E402
    SOURCES, ZETAS, EXPS, OUT, binarize_exp,
)
from glomerulus.configs import podocyte as P                     # noqa: E402

DESEQ_DIR = REPO / "data" / "podocyte_data" / "deseq2_results"
ALPHA = 0.05


def load_full_results(exp: str) -> pd.DataFrame:
    df = pd.read_csv(DESEQ_DIR / f"{exp}_DESeq2_full_results.csv")
    if pd.to_numeric(df["Gene"], errors="coerce").notna().all():
        raise SystemExit(
            f"[airtight] {exp}: the 'Gene' column is a numeric row index, not gene "
            "symbols — the symbols were lost in export. Re-export the DESeq2 full "
            "results with gene SYMBOLS in 'Gene' (e.g. in R: "
            "write.csv(data.frame(Gene=rownames(res), res, row.names=NULL), file)).")
    df = df.set_index("Gene")
    df = df[~df.index.duplicated(keep="first")]
    return df


def airtight_confusion(init, final, res: pd.DataFrame):
    """FP/TN only over DESeq2-tested genes (padj not-NA); untested changes bucketed."""
    common = init.index.intersection(res.index)
    i, f = init.reindex(common), final.reindex(common)
    padj = pd.to_numeric(res["padj"].reindex(common), errors="coerce")
    tested = padj.notna().values
    de = (padj.values < ALPHA) & tested                  # DE = tested & significant
    det = i.notna().values & f.notna().values
    change = det & (i.values != f.values)
    constant = det & (i.values == f.values)

    TP = int(np.sum(change & de))
    FP = int(np.sum(change & tested & ~de))              # strict: tested non-DE only
    FN = int(np.sum(constant & de))
    TN = int(np.sum(constant & tested & ~de))
    change_untested = int(np.sum(change & ~tested))      # DESeq2 made no claim
    n_de = int(de.sum())
    n_change = int(change.sum())

    precision = TP / (TP + FP) if (TP + FP) else np.nan  # honest: tested denom
    recall = TP / (TP + FN) if (TP + FN) else np.nan
    fpr = FP / (FP + TN) if (FP + TN) else np.nan        # real false-positive rate
    untested_frac = change_untested / n_change if n_change else np.nan
    return dict(
        n_tested=int(tested.sum()), n_DE=n_de, n_change=n_change,
        TP=TP, FP=FP, FN=FN, TN=TN, change_untested=change_untested,
        precision_tested=precision, recall=recall, FPR=fpr,
        untested_frac_of_change=untested_frac,
    )


def main():
    res = {e: load_full_results(e) for e in EXPS}        # validates symbols first
    rows = []
    for source, sdir in SOURCES.items():
        for exp in EXPS:
            for z in ZETAS:
                init, final, *_ = binarize_exp(sdir, exp, z)
                cm = airtight_confusion(init, final, res[exp])
                rows.append(dict(source=source, experiment=exp, zeta=z, **cm))
                print(f"{source:9s} {exp:11s} z={z:<5} TP={cm['TP']:4d} FP={cm['FP']:5d} "
                      f"TN={cm['TN']:6d} FN={cm['FN']:3d} untested={cm['change_untested']:5d} "
                      f"prec={cm['precision_tested']:.3f} FPR={cm['FPR']:.4f}", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "statechange_vs_deseq2_airtight.csv", index=False)
    plot(df)
    print("\nWrote:", OUT / "statechange_vs_deseq2_airtight.csv")


def plot(df: pd.DataFrame):
    colors = {"raw": "#1f77b4", "combatseq": "#d62728"}
    fig, axes = plt.subplots(3, 4, figsize=(19, 11), sharex=True)
    for j, exp in enumerate(EXPS):
        for source in SOURCES:
            d = df[(df.experiment == exp) & (df.source == source)].sort_values("zeta")
            c = colors[source]
            axes[0, j].plot(d.zeta, d.precision_tested, "o-", color=c, label=source)
            axes[1, j].plot(d.zeta, d.FPR, "o-", color=c, label=source)
            axes[2, j].plot(d.zeta, d.untested_frac_of_change, "o-", color=c, label=source)
        axes[0, j].set_title(exp)
        axes[2, j].set_xlabel("ζ (bin threshold)")
    axes[0, 0].set_ylabel("precision\n(TP / tested changes)")
    axes[1, 0].set_ylabel("FPR\n(FP / tested negatives)")
    axes[2, 0].set_ylabel("fraction of changes\nDESeq2 never tested")
    for j in range(4):
        axes[1, j].set_yscale("log")
    axes[0, 3].legend(fontsize=8)
    fig.suptitle("Airtight NORDic state-change vs DESeq2 — FP/TN over the TESTED "
                 "universe only (padj not-NA); untested changes bucketed separately.",
                 fontsize=13)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(OUT / "fig_statechange_vs_deseq2_airtight.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    main()
