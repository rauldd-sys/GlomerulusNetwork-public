#!/usr/bin/env python
"""Extend the 3x3 directional confusion (binarization_confusion3x3.py) from {raw,
combatseq} to ALL FIVE binarization pipelines, and collapse it to ONE comparable
score + figure per pipeline.

Reuses the EXACT direction definitions from binarization_confusion3x3:
  * ordinal NaN rung (0 < NaN < 1), signed step, driver-gene exclusion,
  * DESeq2 DEG = padj < PADJ_DEG & |log2FC| > LFC_DEG,
  * 3x3 confusion (DESeq2 Down/NS/Up x binarization Down/NoChg/Up),
  * linear-weighted Cohen's kappa + sign-flip rate.

The two qnorm pipelines (raw, combatseq) are re-binarized on the fly with NORDic
binarize_experiments (as in the original). The three no-qnorm pipelines
(uq, uqlog, uqcombat) are read from the prebinarized NORDic-format tables
(data/<cell>/<dir>/experiments_<prefix>_bin<zeta>.csv) at the inference zeta grid.

For each pipeline the per-experiment 3x3 matrices are POOLED (summed) at each zeta,
giving one kappa(zeta) curve per pipeline -> the single comparable result. Scalars
reported: peak kappa and mean kappa over the grid.

  data/<cell>_data/binarization_validation/
    confusion_pipelines.csv          per cell x pipeline x zeta: pooled metrics
    fig_pipeline_kappa.png           kappa & sign-flip vs zeta, 5 pipelines/cell
    pipeline_score.csv               one row per (cell, pipeline): peak/mean kappa

Run:  /workspaces/biocomp/duran/venvs/nordic/bin/python \
        -c "import sys; sys.path.insert(0,'src')" ...  (PYTHONPATH=src)
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path("/projects/mending/Raul/GlomerulusNetwork")
sys.path.insert(0, str(REPO / "src"))
sys.path.insert(0, str(REPO / "src" / "02_experiment_dataset"))
import binarization_confusion3x3 as C   # reuse the validated direction logic (binarize_exp, etc.)

ZGRID = [round(0.01 + 0.005 * i, 3) for i in range(19)]          # the inference grid
QNORM = {"raw": "raw_counts_split", "combatseq": "combatseq_counts"}
PREBIN = {  # source -> (dir, filename prefix)
    "uq": ("uq_binarized", "uq"),
    "uqlog": ("uqlog_binarized", "uqlog"),
    "uqcombat": ("uq_combat_binarized", "uq_combat"),
}
COLORS = {"raw": "#1f77b4", "combatseq": "#d62728", "uq": "#2ca02c",
          "uqlog": "#9467bd", "uqcombat": "#ff7f0e"}


def zfile(d: Path, prefix: str, z: float) -> Path | None:
    for cand in (f"experiments_{prefix}_bin{z}.csv", f"experiments_{prefix}_bin{z:g}.csv"):
        p = d / cand
        if p.exists():
            return p
    return None


def prebin_init_final(base: Path, sub: str, prefix: str, cfg: dict, z: float):
    """init/final ordinal signatures for one experiment from a prebinarized table."""
    p = zfile(base / sub, prefix, z)
    if p is None:
        return None
    t = pd.read_csv(p, index_col=0)
    t = t.drop(index=[m for m in C.METADATA_ROWS if m in t.index])
    cond = f"{cfg['perturbed']}_{cfg['perturbation']}_{cfg['cell_line']}"
    if cond not in t.columns:                       # fallback: find by perturbed gene
        cand = [c for c in t.columns if not c.startswith("initial_")
                and c.startswith(f"{cfg['perturbed']}_{cfg['perturbation']}")]
        if not cand:
            return None
        cond = cand[0]
    init = pd.to_numeric(t[f"initial_{cond}"], errors="coerce")
    final = pd.to_numeric(t[cond], errors="coerce")
    return init, final


def init_final(ds, base: Path, source: str, exp: str, z: float):
    if source in QNORM:
        return C.binarize_exp(ds, base / QNORM[source], exp, z)
    sub, prefix = PREBIN[source]
    return prebin_init_final(base, sub, prefix, ds.P.EXPERIMENTS[exp], z)


def run_cell(cell: str):
    ds = C.get_dataset(cell)
    base = REPO / "data" / f"{cell}_data"
    res = {e: C.load_deseq_symbols(ds, e) for e in ds.exps}
    rows = []
    for source in list(QNORM) + list(PREBIN):
        for z in ZGRID:
            O = np.zeros((3, 3))                       # pooled across experiments
            for exp in ds.exps:
                drv, _ = C.driver_of(ds.P, exp)
                got = init_final(ds, base, source, exp, z)
                if got is None:
                    continue
                init, final = got
                c = C.directional_codes(init, final, res[exp], drv)
                O += C.confusion(c["de_code"], c["bin_code"], c["tested"])
            m = C.metrics_from_O(O)
            rows.append(dict(cell=cell, pipeline=source, zeta=z,
                             kappa_w=m["kappa_w"], sign_flip_rate=m["sign_flip_rate"],
                             recall_up=m["recall_up"], recall_down=m["recall_down"],
                             n_scored=m["n_scored"]))
            print(f"{cell:9s} {source:9s} z={z:<5} kappa={m['kappa_w']:.3f} "
                  f"flip_rate={m['sign_flip_rate'] if not np.isnan(m['sign_flip_rate']) else 0:.2f}",
                  flush=True)
    return pd.DataFrame(rows), ds.out


def main():
    cells = sys.argv[1:] or ["podocyte", "pec"]
    alldf, scores = [], []
    for cell in cells:
        df, out = run_cell(cell)
        df.to_csv(out / "confusion_pipelines.csv", index=False)
        alldf.append((cell, df, out))
        df["recall_dir"] = df[["recall_up", "recall_down"]].mean(axis=1)
        for pl, g in df.groupby("pipeline"):
            g = g.dropna(subset=["kappa_w"])
            scores.append(dict(cell=cell, pipeline=pl,
                               mean_recall=round(g.recall_dir.mean(), 3) if len(g) else np.nan,
                               peak_recall=round(g.recall_dir.max(), 3) if len(g) else np.nan,
                               mean_kappa=round(g.kappa_w.mean(), 3) if len(g) else np.nan,
                               peak_kappa=round(g.kappa_w.max(), 3) if len(g) else np.nan,
                               mean_sign_flip=round(g.sign_flip_rate.mean(), 3) if len(g) else np.nan))
    sc = pd.DataFrame(scores)
    sc.to_csv(alldf[0][2].parent / "pipeline_score.csv", index=False)
    print("\n===== one score per pipeline (ranked by mean kappa) =====")
    for cell in cells:
        print(f"\n[{cell}]")
        print(sc[sc.cell == cell].sort_values("mean_kappa", ascending=False).to_string(index=False))

    # figure: directional recall (headline) + kappa + sign-flip vs zeta, 5 pipelines/cell
    fig, axes = plt.subplots(3, len(alldf), figsize=(6.2 * len(alldf), 11), squeeze=False)
    for j, (cell, df, _) in enumerate(alldf):
        df = df.copy(); df["recall_dir"] = df[["recall_up", "recall_down"]].mean(axis=1)
        for pl, g in df.groupby("pipeline"):
            g = g.sort_values("zeta")
            axes[0, j].plot(g.zeta, g.recall_dir, "o-", color=COLORS[pl], label=pl, ms=4)
            axes[1, j].plot(g.zeta, g.kappa_w, "o-", color=COLORS[pl], label=pl, ms=4)
            axes[2, j].plot(g.zeta, g.sign_flip_rate, "o-", color=COLORS[pl], label=pl, ms=4)
        axes[0, j].set_title(f"[{cell}] DESeq2-direction fidelity")
        axes[0, j].set_ylabel("directional recall\n(DEGs recovered correctly →1)")
        axes[1, j].set_ylabel("linear-weighted κ  (→1)")
        axes[2, j].set_ylabel("sign-flip rate  (→0 = never wrong)")
        axes[2, j].set_xlabel("ζ (binarization threshold)")
        axes[0, j].legend(fontsize=8, title="pipeline")
        for r in range(3):
            axes[r, j].set_ylim(-0.02, 1.02)
    fig.suptitle("Binarization-pipeline fidelity to DESeq2 direction (pooled 3×3, "
                 "ordinal NaN, DEG: padj<%.3g & |log2FC|>%.1f)" % (C.PADJ_DEG, C.LFC_DEG),
                 fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    figpath = alldf[0][2].parent / "fig_pipeline_kappa.png"
    fig.savefig(figpath, dpi=140); plt.close(fig)
    print(f"\nwrote {figpath}  and pipeline_score.csv")


if __name__ == "__main__":
    main()
