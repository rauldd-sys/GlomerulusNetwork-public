#!/usr/bin/env python
"""Validate NORDic binarization against DESeq2 DE — the STATE-CHANGE way.

WHY this exists (fixes the old recovery/agreement heatmaps):
  NORDic binarization gives an ABSOLUTE ON/OFF state per gene per condition.
  DESeq2 gives a DIFFERENTIAL call (ctrl vs treated). Comparing absolute state
  to differential is a category error -> the old <1% overlap. But NORDic's
  actual *constraint* is the init->final TRANSITION, and a binarized STATE-CHANGE
  (init != final, both determinate) IS a differential claim. So we compare
  NORDic state-changes against DESeq2 DE, per experiment, WITHIN experiment
  (DESeq2 is statistically clean there: ctrl-vs-treated, single batch/lab/line).

WHAT it produces (data/podocyte_data/binarization_validation/):
  statechange_vs_deseq2.csv  - per source x experiment x zeta: 2x2 + metrics
  permutation_null.csv       - per source x experiment x zeta: observed vs label-shuffle null
  fig_statechange_vs_deseq2.png
  fig_permutation_null.png

Full sweep, NOTHING eliminated (no gene filter), both raw and ComBat-seq
binarization, all thresholds. No solver. Deterministic (fixed RNG for perms).

Run with the GlomerulusNetwork venv:
  /projects/mending/Raul/GlomerulusNetwork/.venv/bin/python \
      src/02_experiment_dataset/binarization_validation_sweep.py
"""
from __future__ import annotations

import itertools
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

REPO = Path("/projects/mending/Raul/GlomerulusNetwork")
sys.path.insert(0, str(REPO / "src"))
from glomerulus.collapse import collapse_signature                    # noqa: E402
from glomerulus.configs import podocyte as P                          # noqa: E402
from NORDic.UTILS.utils_state import binarize_experiments             # noqa: E402

try:
    from scipy.stats import hypergeom
except Exception:                                                     # pragma: no cover
    hypergeom = None

DATA = REPO / "data" / "podocyte_data"
OUT = DATA / "binarization_validation"
OUT.mkdir(parents=True, exist_ok=True)

SOURCES = {
    "raw": DATA / "raw_counts_split",
    "combatseq": DATA / "combatseq_counts",
}
METADATA_ROWS = ["annotation", "perturbed", "perturbation", "cell_line", "sigid"]
ZETAS = [0.01, 0.025, 0.05, 0.075, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50]
MIN_DET = 2
N_PERM_CAP = 200
RNG = np.random.default_rng(123456)
EXPS = list(P.EXPERIMENTS)            # VASN_KD, LATS2_OE, RARRES1_OE, GPR124_OE


def load_deseq() -> pd.DataFrame:
    """experiments_DESeq2.csv -> genes x condition cols, values '0'/'1'/'' (empty=not-DE)."""
    d = pd.read_csv(DATA / "experiments_DESeq2.csv", index_col=0, keep_default_na=False)
    d = d.drop(index=[m for m in METADATA_ROWS if m in d.index])
    return d[~d.index.duplicated(keep="first")]


def binarize_exp(source_dir: Path, exp: str, zeta: float):
    """Return (init, final, binmat, ctrl_cols, treat_cols) for one experiment."""
    cfg = P.EXPERIMENTS[exp]
    counts = pd.read_csv(source_dir / P.RAW_COUNT_FILES[exp], index_col=0)
    counts = counts.drop(index=[m for m in METADATA_ROWS if m in counts.index])
    counts = counts[~counts.index.duplicated(keep="first")]
    ctrl, treat = cfg["controls"], cfg["treated"]
    sub = counts[ctrl + treat]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        binmat = binarize_experiments(sub.astype(float), thres=zeta, njobs=1)
    init = collapse_signature(binmat, ctrl, min_determinate=MIN_DET)
    final = collapse_signature(binmat, treat, min_determinate=MIN_DET)
    return init, final, binmat, ctrl, treat


def confusion(init, final, de_series):
    """2x2 of NORDic state-change vs DESeq2 DE over the shared gene universe."""
    common = init.index.intersection(de_series.index)
    i, f = init.reindex(common), final.reindex(common)
    de_vals = de_series.reindex(common)
    de = (de_vals != "").values                          # DESeq2 DE boolean
    det = i.notna().values & f.notna().values
    change = det & (i.values != f.values)
    constant = det & (i.values == f.values)
    de_dir_up = (de_vals == "1").values                  # DESeq2 up

    TP = int(np.sum(change & de))
    FP = int(np.sum(change & ~de))
    FN = int(np.sum(constant & de))                      # determinate-constant but DE
    TN = int(np.sum(constant & ~de))
    abstain_de = int(np.sum(~det & de))
    n_uni = len(common)
    n_de = int(de.sum())
    n_change = int(change.sum())

    # direction concordance on the TP set: NORDic up = final==1 (init!=final)
    tp_mask = change & de
    nordic_up = (f.values == 1)
    concord = float(np.mean(nordic_up[tp_mask] == de_dir_up[tp_mask])) if TP else np.nan

    prec = TP / n_change if n_change else np.nan
    rec_det = TP / (TP + FN) if (TP + FN) else np.nan
    rec_all = TP / n_de if n_de else np.nan
    cover = (TP + FN) / n_de if n_de else np.nan
    base = n_de / n_uni if n_uni else np.nan
    enrich = (prec / base) if (base and not np.isnan(prec)) else np.nan
    if hypergeom is not None and n_change and n_de:
        pval = float(hypergeom.sf(TP - 1, n_uni, n_de, n_change))
    else:
        pval = np.nan
    return dict(
        n_universe=n_uni, n_DE=n_de, n_change=n_change, n_determinate=int(det.sum()),
        TP=TP, FP=FP, FN_det=FN, TN=TN, abstain_DE=abstain_de,
        precision=prec, recall_det=rec_det, recall_all=rec_all, coverage_DE=cover,
        enrichment=enrich, hypergeom_p=pval, direction_concord=concord,
    )


def perm_null(binmat, ctrl, treat, n_change_obs):
    """Label-shuffle null on #state-changes. Binarization is label-free, so only
    the collapse grouping is permuted -> background rate of apparent changes."""
    samples = list(ctrl) + list(treat)
    k = len(ctrl)
    all_splits = list(itertools.combinations(range(len(samples)), k))
    # drop the true split AND its complement (same change-set under symmetry)
    true_set = frozenset(range(k))
    splits = [s for s in all_splits
              if frozenset(s) != true_set
              and frozenset(s) != frozenset(range(k, len(samples)))]
    if len(splits) > N_PERM_CAP:
        idx = RNG.choice(len(splits), N_PERM_CAP, replace=False)
        splits = [splits[j] for j in idx]
    counts = []
    for s in splits:
        a = [samples[j] for j in s]
        b = [samples[j] for j in range(len(samples)) if j not in s]
        ia = collapse_signature(binmat, a, min_determinate=MIN_DET)
        ib = collapse_signature(binmat, b, min_determinate=MIN_DET)
        det = ia.notna().values & ib.notna().values
        counts.append(int(np.sum(det & (ia.values != ib.values))))
    counts = np.array(counts, dtype=float)
    mean, std = counts.mean(), counts.std(ddof=1) if len(counts) > 1 else 0.0
    z = (n_change_obs - mean) / std if std > 0 else np.nan
    emp_p = float((np.sum(counts >= n_change_obs) + 1) / (len(counts) + 1))
    return dict(
        n_perm=len(counts), null_mean=mean, null_std=std,
        null_lo=float(np.percentile(counts, 2.5)),
        null_hi=float(np.percentile(counts, 97.5)),
        z=z, emp_p=emp_p, signal_ratio=(n_change_obs / mean) if mean > 0 else np.nan,
    )


def main():
    deseq = load_deseq()
    rows_cmp, rows_null = [], []
    for source, sdir in SOURCES.items():
        for exp in EXPS:
            col = P.EXPERIMENTS[exp]["deseq2_col"]
            de_series = deseq[col]
            for z in ZETAS:
                init, final, binmat, ctrl, treat = binarize_exp(sdir, exp, z)
                cm = confusion(init, final, de_series)
                rows_cmp.append(dict(source=source, experiment=exp, zeta=z, **cm))
                nm = perm_null(binmat, ctrl, treat, cm["n_change"])
                rows_null.append(dict(source=source, experiment=exp, zeta=z,
                                      n_change=cm["n_change"], **nm))
                print(f"{source:9s} {exp:11s} z={z:<5} "
                      f"chg={cm['n_change']:6d} DE={cm['n_DE']:4d} TP={cm['TP']:4d} "
                      f"enrich={cm['enrichment']:.1f} null={nm['null_mean']:.0f} "
                      f"z={nm['z']:.1f}", flush=True)
    cmp = pd.DataFrame(rows_cmp)
    null = pd.DataFrame(rows_null)
    cmp.to_csv(OUT / "statechange_vs_deseq2.csv", index=False)
    null.to_csv(OUT / "permutation_null.csv", index=False)
    plot_metrics(cmp)
    plot_null(null)
    print("\nWrote:", OUT)


def plot_metrics(cmp: pd.DataFrame):
    colors = {"raw": "#1f77b4", "combatseq": "#d62728"}
    fig, axes = plt.subplots(3, 4, figsize=(19, 11), sharex=True)
    for j, exp in enumerate(EXPS):
        n_de = int(cmp[cmp.experiment == exp]["n_DE"].iloc[0])
        for source in SOURCES:
            d = cmp[(cmp.experiment == exp) & (cmp.source == source)].sort_values("zeta")
            c = colors[source]
            axes[0, j].plot(d.zeta, d.enrichment, "o-", color=c, label=source)
            axes[1, j].plot(d.zeta, d.recall_det, "o-", color=c, label=f"{source} recall|det")
            axes[1, j].plot(d.zeta, d.coverage_DE, "s--", color=c, alpha=.5,
                            label=f"{source} coverage")
            axes[2, j].plot(d.zeta, d.n_change, "o-", color=c, label=f"{source} #change")
        axes[0, j].axhline(1, color="grey", ls=":", lw=1)
        axes[0, j].set_title(f"{exp}  (DESeq2 DEGs={n_de})")
        axes[2, j].axhline(n_de, color="green", ls=":", lw=1, label="#DEGs")
        axes[2, j].set_xlabel("ζ (bin threshold)")
    axes[0, 0].set_ylabel("DEG enrichment in\nstate-change set (×, log)")
    axes[1, 0].set_ylabel("recall / coverage of DEGs")
    axes[2, 0].set_ylabel("# NORDic state-changes (log)")
    for j in range(4):
        axes[0, j].set_yscale("log")
        axes[2, j].set_yscale("log")
    axes[0, 3].legend(fontsize=8)
    axes[1, 0].legend(fontsize=7)
    axes[2, 3].legend(fontsize=8)
    fig.suptitle("NORDic state-change (init≠final) vs DESeq2 DE — per experiment, "
                 "within-experiment.  Enrichment>1 = change-set captures DEGs above chance.",
                 fontsize=13)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(OUT / "fig_statechange_vs_deseq2.png", dpi=130)
    plt.close(fig)


def plot_null(null: pd.DataFrame):
    colors = {"raw": "#1f77b4", "combatseq": "#d62728"}
    fig, axes = plt.subplots(1, 4, figsize=(19, 4.6), sharex=True)
    for j, exp in enumerate(EXPS):
        ax = axes[j]
        for source in SOURCES:
            d = null[(null.experiment == exp) & (null.source == source)].sort_values("zeta")
            c = colors[source]
            ax.fill_between(d.zeta, d.null_lo, d.null_hi, color=c, alpha=.15)
            ax.plot(d.zeta, d.null_mean, "--", color=c, lw=1, alpha=.7)
            ax.plot(d.zeta, d.n_change, "o-", color=c, label=source)
        ax.set_yscale("log")
        ax.set_title(exp)
        ax.set_xlabel("ζ (bin threshold)")
    axes[0].set_ylabel("# state-changes\nobserved vs label-shuffle null (band=95%)")
    axes[3].legend(fontsize=8)
    fig.suptitle("Permutation null: observed state-changes vs ctrl/treated label shuffle.  "
                 "Observed above the band = contrast carries signal beyond sampling noise.",
                 fontsize=13)
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    fig.savefig(OUT / "fig_permutation_null.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    main()
