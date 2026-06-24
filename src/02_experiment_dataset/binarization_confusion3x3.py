#!/usr/bin/env python
"""3x3 directional confusion: NORDic binarized state-change vs DESeq2 DE.

The directional generalization of binarization_validation_airtight.py. That
script asked "did the gene change?" (2x2). This one asks "did it change in the
RIGHT DIRECTION?" by splitting BOTH axes by sign, so a sign flip (binarization
says up, DESeq2 says down) gets its own cell instead of hiding inside TP.

ORDINAL NaN is the PRIMARY mapping, because in NORDic 1 = high, 0 = low and
NaN = the intermediate/median rung (it is a LEVEL, not "missing"). So the rungs
are ordered 0 < NaN < 1 and every transition has an unambiguous sign:
    rung: 0 -> 0,  NaN -> 1,  1 -> 2     (step = rung_final - rung_init)
    0->1 (+2) up        0->NaN (+1) up        NaN->1 (+1) up
    1->0 (-2) down      1->NaN (-1) down      NaN->0 (-1) down
    0->0 / 1->1 / NaN->NaN (0) no-change
DETERMINATE-ONLY (0<->1 only; any NaN endpoint dropped) is reported alongside as
the HIGH-CONFIDENCE subset — not a rival truth, just the precision-focused slice.

CAVEATS baked into the metrics (NOT optional reframing):
  * The two axes share the same input counts, so this is DISCRETIZATION FIDELITY,
    not external validation. Accuracy is meaningless here (TN is trivially huge);
    we report per-direction precision/recall, the SIGN-FLIP rate, and a
    linear-weighted Cohen's kappa (penalizes up<->down twice as hard as
    up<->no-change — the correct ordinal summary).
  * DESeq2 ground truth uses the TESTED universe only (padj not-NA); untested
    genes are reported as a margin, never folded into NS.
  * The perturbed DRIVER gene is EXCLUDED (its OE/KD label is imposed by design;
    VASN_KD has no transcript change, RARRES1_OE reads down as a cDNA-OE artifact
    -> including them would manufacture sign flips). Its own call is printed.

Magnitude concordance (separate figure) lives in fig_magnitude_concordance.png:
bigger binarized jumps should track bigger |log2FC| — corroborates that NaN
really is the middle rung and not noise.

Works for either cell type via --cell {podocyte,pec} (same binarization machinery,
different config module + data dir). Outputs to
<data>/<cell>_data/binarization_validation/:
  confusion3x3.csv                 - per source x exp x zeta: 9 cells + metrics
  magnitude_concordance.csv        - per source x exp x zeta: Spearman(step, LFC)
  fig_confusion3x3_heatmap.png     - 3x3 grids at the focus zeta
  fig_confusion3x3_metrics.png     - kappa / recall / sign-flip across zeta
  fig_magnitude_concordance.png    - signed-step vs log2FC (separate figure)

Run with the GlomerulusNetwork venv:
  /projects/mending/Raul/GlomerulusNetwork/.venv/bin/python \
      src/02_experiment_dataset/binarization_confusion3x3.py \
      [--cell podocyte|pec] [--focus-zeta 0.10]
"""
from __future__ import annotations

import argparse
import sys
import warnings
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

REPO = Path("/projects/mending/Raul/GlomerulusNetwork")
sys.path.insert(0, str(REPO / "src"))
from glomerulus.collapse import collapse_signature                   # noqa: E402
from NORDic.UTILS.utils_state import binarize_experiments            # noqa: E402

DATA = REPO / "data"
# A gene is a DESeq2 DEG iff padj < PADJ_DEG AND |log2FoldChange| > LFC_DEG.
# Tested-but-not-DEG (incl. significant-but-small-FC) -> NS. (CLI-overridable.)
PADJ_DEG = 0.005
LFC_DEG = 1.5
ZETAS = [0.01, 0.025, 0.05, 0.075, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50]
MIN_DET = 2
METADATA_ROWS = ["annotation", "perturbed", "perturbation", "cell_line", "sigid"]

# ordered category codes used on BOTH axes: Down=0, Neutral=1, Up=2
DOWN, NEU, UP = 0, 1, 2
PRED_LBL = ["Down", "NoChg", "Up"]   # binarization axis neutral = "NoChg"
TRUTH_LBL = ["Down", "NS", "Up"]     # DESeq2 axis neutral = "NS" (not significant)


# ---------------------------------------------------------------- datasets ----
@dataclass
class Dataset:
    name: str
    P: object                        # config module (glomerulus.configs.<cell>)
    exps: list
    sources: dict                    # label -> counts dir Path
    deseq_dir: Path
    deseq_fname: Callable            # exp -> DESeq2 results filename (symbols in 'Gene')
    out: Path


def get_dataset(cell: str) -> Dataset:
    if cell == "podocyte":
        from glomerulus.configs import podocyte as P
        base = DATA / "podocyte_data"
        # podocyte *_full_results.csv lost symbols in export -> use the symbols re-export
        deseq_fname = lambda e: f"{e}_DESeq2_symbols.csv"            # noqa: E731
    elif cell == "pec":
        from glomerulus.configs import pec as P
        base = DATA / "pec_data"
        # cross-species: use the DESeq2 PERFORMED ON HUMAN-ORTHOLOG counts (same space
        # as the binarized raw_counts_split), NOT native mouse/rat mapped afterward.
        # Gene column already holds HGNC symbols; fuller universe than the symbols subset.
        deseq_fname = lambda e: f"PARCC_DESeq2_{e}_results_full_results_human.csv"  # noqa: E731
    else:
        sys.exit(f"unknown --cell {cell!r} (expected podocyte|pec)")
    out = base / "binarization_validation"
    out.mkdir(parents=True, exist_ok=True)
    return Dataset(
        name=cell, P=P, exps=list(P.EXPERIMENTS),
        sources={"raw": base / "raw_counts_split", "combatseq": base / "combatseq_counts"},
        deseq_dir=base / "deseq2_results", deseq_fname=deseq_fname, out=out,
    )


def count_file(P, exp: str) -> str:
    """Per-exp split-counts filename: podocyte has a RAW_COUNT_FILES map (the split
    names); pec has none and keeps the name in cfg['file']."""
    if hasattr(P, "RAW_COUNT_FILES"):
        return P.RAW_COUNT_FILES[exp]
    return P.EXPERIMENTS[exp]["file"]


def driver_of(P, exp: str) -> tuple[str, str]:
    """(perturbed gene, perturbation type) — from config, falling back to the name."""
    cfg = P.EXPERIMENTS[exp]
    drv = cfg.get("perturbed") or exp.rsplit("_", 1)[0]
    ptype = cfg.get("perturbation") or exp.rsplit("_", 1)[1]
    return drv, ptype


def binarize_exp(ds: Dataset, source_dir: Path, exp: str, zeta: float):
    """(init, final) collapsed ordinal signatures for one experiment (0/1/NaN)."""
    cfg = ds.P.EXPERIMENTS[exp]
    counts = pd.read_csv(source_dir / count_file(ds.P, exp), index_col=0)
    counts = counts.drop(index=[m for m in METADATA_ROWS if m in counts.index])
    counts = counts[~counts.index.duplicated(keep="first")]
    ctrl, treat = cfg["controls"], cfg["treated"]
    sub = counts[ctrl + treat].astype(float)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        binmat = binarize_experiments(sub, thres=zeta, njobs=1)
    init = collapse_signature(binmat, ctrl, min_determinate=MIN_DET)
    final = collapse_signature(binmat, treat, min_determinate=MIN_DET)
    return init, final


def load_deseq_symbols(ds: Dataset, exp: str) -> pd.DataFrame:
    """Symbol-keyed DESeq2 table (ds.deseq_fname) with log2FoldChange + padj.

    Must have gene SYMBOLS in 'Gene'. Podocyte uses the *_DESeq2_symbols.csv
    re-export (the *_full_results.csv lost symbols to a numeric row index); PEC
    uses the human-ortholog DESeq2 (*_full_results_human.csv), whose 'Gene' is
    already HGNC and which lives in the same space as the binarized counts.
    """
    df = pd.read_csv(ds.deseq_dir / ds.deseq_fname(exp))
    if pd.to_numeric(df["Gene"], errors="coerce").notna().all():
        raise SystemExit(f"[confusion3x3] {exp}: 'Gene' column is numeric, not symbols.")
    df = df.set_index("Gene")
    return df[~df.index.duplicated(keep="first")]


# --------------------------------------------------------------- core math ----
def _rung(v: np.ndarray) -> np.ndarray:
    """Ordinal rung of a binarized state: 0->0 (low), NaN->1 (median), 1->2 (high)."""
    return np.where(np.isnan(v), 1, np.where(v >= 0.5, 2, 0)).astype(int)


def directional_codes(init, final, res: pd.DataFrame, driver: str):
    """Per-gene aligned arrays over the DESeq2-tested universe (driver excluded)."""
    common = init.index.intersection(res.index).drop(driver, errors="ignore")
    i = init.reindex(common).to_numpy(dtype=float)
    f = final.reindex(common).to_numpy(dtype=float)
    padj = pd.to_numeric(res["padj"].reindex(common), errors="coerce").to_numpy()
    lfc = pd.to_numeric(res["log2FoldChange"].reindex(common), errors="coerce").to_numpy()

    tested = np.isfinite(padj) & np.isfinite(lfc)
    deg = tested & (padj < PADJ_DEG) & (np.abs(lfc) > LFC_DEG)   # strict DEG call

    step = _rung(f) - _rung(i)                      # -2..+2
    bin_code = (np.sign(step) + 1).astype(int)      # Down=0, NoChg=1, Up=2
    determinate = ~np.isnan(i) & ~np.isnan(f)       # both endpoints 0/1

    de_code = np.full(common.size, NEU, dtype=int)  # default NS (tested, not a DEG)
    de_code[deg & (lfc > 0)] = UP
    de_code[deg & (lfc < 0)] = DOWN

    return dict(
        n_common=common.size, tested=tested, determinate=determinate,
        step=step, bin_code=bin_code, de_code=de_code, lfc=lfc,
        n_untested=int((~tested).sum()),
    )


def confusion(de_code, bin_code, mask) -> np.ndarray:
    """3x3 counts: rows = DESeq2 truth (Down/NS/Up), cols = binarization (Down/NoChg/Up)."""
    O = np.zeros((3, 3), dtype=float)
    np.add.at(O, (de_code[mask], bin_code[mask]), 1)
    return O


def kappa_from_matrix(O: np.ndarray, k: int = 3) -> float:
    """Linear-weighted Cohen's kappa on the ordered categories."""
    O = np.asarray(O, float)
    n = O.sum()
    if n == 0:
        return np.nan
    idx = np.arange(k)
    W = np.abs(np.subtract.outer(idx, idx)) / (k - 1)   # linear DISAGREEMENT weights
    E = np.outer(O.sum(1), O.sum(0)) / n
    denom = (W * E).sum()
    return np.nan if denom == 0 else float(1 - (W * O).sum() / denom)


def metrics_from_O(O: np.ndarray, tag: str = "") -> dict:
    """Per-direction precision/recall, sign-flip rate, weighted kappa from a 3x3."""
    s = f"_{tag}" if tag else ""
    def d(num, den):
        return float(num / den) if den else np.nan
    sign_flip = O[UP, DOWN] + O[DOWN, UP]                # truth up/pred down + truth down/pred up
    both_dir = O[np.ix_([DOWN, UP], [DOWN, UP])].sum()   # both axes call a direction
    return {
        f"recall_up{s}":    d(O[UP, UP], O[UP, :].sum()),
        f"recall_down{s}":  d(O[DOWN, DOWN], O[DOWN, :].sum()),
        f"prec_up{s}":      d(O[UP, UP], O[:, UP].sum()),
        f"prec_down{s}":    d(O[DOWN, DOWN], O[:, DOWN].sum()),
        f"sign_flip{s}":    int(sign_flip),
        f"sign_flip_rate{s}": d(sign_flip, both_dir),
        f"kappa_w{s}":      kappa_from_matrix(O),
        f"n_scored{s}":     int(O.sum()),
    }


def flatten_cells(O: np.ndarray, tag: str = "") -> dict:
    """The 9 raw cells as columns, e.g. TUp_PDown (truth Up, pred Down) = a sign flip."""
    s = f"_{tag}" if tag else ""
    out = {}
    for ti, tl in zip((DOWN, NEU, UP), TRUTH_LBL):
        for pi, pl in zip((DOWN, NEU, UP), PRED_LBL):
            out[f"T{tl}_P{pl}{s}"] = int(O[ti, pi])
    return out


# --------------------------------------------------------------------- run ----
def run(ds: Dataset, focus_zeta: float):
    res = {e: load_deseq_symbols(ds, e) for e in ds.exps}   # validates gene symbols
    rows, mag_rows = [], []
    focus = {}                                              # (source, exp) -> arrays @ focus zeta

    for source, sdir in ds.sources.items():
        for exp in ds.exps:
            driver, ptype = driver_of(ds.P, exp)
            for z in ZETAS:
                init, final = binarize_exp(ds, sdir, exp, z)
                c = directional_codes(init, final, res[exp], driver)
                tested, det = c["tested"], c["determinate"]
                de, bc, step, lfc = c["de_code"], c["bin_code"], c["step"], c["lfc"]

                O = confusion(de, bc, tested)            # ordinal (primary)
                O_det = confusion(de, bc, tested & det)  # high-confidence subset

                m = tested                               # magnitude needs an LFC
                rho, prho = (spearmanr(step[m], lfc[m]) if m.sum() > 2 else (np.nan, np.nan))

                row = dict(
                    cell=ds.name, source=source, experiment=exp, zeta=z,
                    n_common=c["n_common"], n_tested=int(tested.sum()),
                    n_untested=c["n_untested"], n_determinate=int(det.sum()),
                    n_halfstep=int((np.abs(step) == 1).sum()),
                    n_fullstep=int((np.abs(step) == 2).sum()),
                    **flatten_cells(O), **metrics_from_O(O),
                    **flatten_cells(O_det, "det"), **metrics_from_O(O_det, "det"),
                )
                rows.append(row)
                mag_rows.append(dict(cell=ds.name, source=source, experiment=exp, zeta=z,
                                     spearman_rho=float(rho), spearman_p=float(prho),
                                     **{f"medianLFC_step{k:+d}":
                                        float(np.median(lfc[m & (step == k)]))
                                        if (m & (step == k)).any() else np.nan
                                        for k in (-2, -1, 0, 1, 2)}))

                if abs(z - focus_zeta) < 1e-9:
                    focus[(source, exp)] = dict(O=O, O_det=O_det, step=step[m],
                                                lfc=lfc[m], rho=rho,
                                                kw=row["kappa_w"], sf=row["sign_flip"])

                print(f"{ds.name:9s} {source:9s} {exp:13s} z={z:<5} "
                      f"flips={row['sign_flip']:3d} "
                      f"R_up={row['recall_up'] if not np.isnan(row['recall_up']) else 0:.2f} "
                      f"R_dn={row['recall_down'] if not np.isnan(row['recall_down']) else 0:.2f} "
                      f"kappa={row['kappa_w']:.2f} rho={rho:.2f}", flush=True)

            # driver self-control (excluded from the matrix) — print for transparency
            init, final = binarize_exp(ds, sdir, exp, focus_zeta)
            di, df_ = init.get(driver, np.nan), final.get(driver, np.nan)
            dstep = int(_rung(np.array([df_]))[0] - _rung(np.array([di]))[0])
            dlfc = res[exp]["log2FoldChange"].get(driver, np.nan)
            print(f"  driver {driver:9s} ({ptype}): bin {di}->{df_} step={dstep:+d}  "
                  f"DESeq2 LFC={dlfc}")

    df = pd.DataFrame(rows)
    mag = pd.DataFrame(mag_rows)
    df.to_csv(ds.out / "confusion3x3.csv", index=False)
    mag.to_csv(ds.out / "magnitude_concordance.csv", index=False)
    plot_heatmaps(ds, focus, focus_zeta)
    plot_metrics(ds, df)
    plot_magnitude(ds, focus, focus_zeta)          # SEPARATE figure, as requested
    plot_deg_only(ds, focus, focus_zeta)           # 3x2: DESeq2-DEG rows only
    print(f"\n[DEG def] padj<{PADJ_DEG}  &  |log2FC|>{LFC_DEG}")
    print("Wrote:", ds.out)


# ---------------------------------------------------------------- plotting ----
def plot_heatmaps(ds: Dataset, focus: dict, zeta: float):
    nr, nc = len(ds.exps), len(ds.sources)
    fig, axes = plt.subplots(nr, nc, figsize=(4.2 * nc, 3.6 * nr), squeeze=False)
    for r, exp in enumerate(ds.exps):
        for cc, source in enumerate(ds.sources):
            ax = axes[r, cc]
            d = focus.get((source, exp))
            if d is None:
                ax.axis("off"); continue
            O = d["O"]
            ax.imshow(O, cmap="Blues", norm=matplotlib.colors.LogNorm(vmin=1,
                      vmax=max(O.max(), 1)))
            for ti in range(3):
                for pi in range(3):
                    edge = (ti, pi) in {(UP, DOWN), (DOWN, UP)}      # sign-flip corners
                    ax.text(pi, ti, int(O[ti, pi]), ha="center", va="center",
                            color="crimson" if edge else "black",
                            fontweight="bold" if edge else "normal", fontsize=11)
            ax.set_xticks(range(3)); ax.set_xticklabels(PRED_LBL, fontsize=8)
            ax.set_yticks(range(3)); ax.set_yticklabels(TRUTH_LBL, fontsize=8)
            ax.set_title(f"{exp} / {source}\nκ={d['kw']:.2f}  flips={d['sf']}", fontsize=9)
            if r == nr - 1:
                ax.set_xlabel("binarization", fontsize=8)
            if cc == 0:
                ax.set_ylabel("DESeq2", fontsize=8)
    fig.suptitle(f"[{ds.name}] 3x3 directional confusion @ ζ={zeta} (ordinal NaN). "
                 f"Rows=DESeq2 truth, cols=binarization. Red corners = sign flips.",
                 fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(ds.out / "fig_confusion3x3_heatmap.png", dpi=130)
    plt.close(fig)


def plot_metrics(ds: Dataset, df: pd.DataFrame):
    colors = {"raw": "#1f77b4", "combatseq": "#d62728"}
    nc = len(ds.exps)
    fig, axes = plt.subplots(3, nc, figsize=(4.6 * nc, 10), sharex=True, squeeze=False)
    for j, exp in enumerate(ds.exps):
        for source in ds.sources:
            d = df[(df.experiment == exp) & (df.source == source)].sort_values("zeta")
            c = colors.get(source, "#444")
            axes[0, j].plot(d.zeta, d.kappa_w, "o-", color=c, label=f"{source} ordinal")
            axes[0, j].plot(d.zeta, d.kappa_w_det, "s--", color=c, alpha=.55,
                            label=f"{source} det-only")
            axes[1, j].plot(d.zeta, d.recall_up, "o-", color=c, label=f"{source} up")
            axes[1, j].plot(d.zeta, d.recall_down, "s--", color=c, alpha=.6,
                            label=f"{source} down")
            axes[2, j].plot(d.zeta, d.sign_flip_rate, "o-", color=c, label=source)
        axes[0, j].set_title(exp)
        axes[2, j].set_xlabel("ζ (bin threshold)")
        for r in range(3):
            axes[r, j].set_ylim(-0.02, 1.02)
    axes[0, 0].set_ylabel("linear-weighted κ\n(ordinal vs det-only)")
    axes[1, 0].set_ylabel("recall (up / down)")
    axes[2, 0].set_ylabel("sign-flip rate\n(up↔down | both directional)")
    axes[0, -1].legend(fontsize=7)
    axes[1, -1].legend(fontsize=7)
    fig.suptitle(f"[{ds.name}] Directional agreement across ζ — binarized state-change vs "
                 "DESeq2. κ→1 = ordinal-faithful; sign-flip rate→0 = never wrong on direction.",
                 fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(ds.out / "fig_confusion3x3_metrics.png", dpi=130)
    plt.close(fig)


def plot_magnitude(ds: Dataset, focus: dict, zeta: float):
    """SEPARATE figure: log2FC distribution per signed binarization step."""
    steps = [-2, -1, 0, 1, 2]
    nr, nc = len(ds.sources), len(ds.exps)
    fig, axes = plt.subplots(nr, nc, figsize=(4.3 * nc, 3.8 * nr), sharey=True, squeeze=False)
    for r, source in enumerate(ds.sources):
        for cc, exp in enumerate(ds.exps):
            ax = axes[r, cc]
            d = focus.get((source, exp))
            if d is None:
                ax.axis("off"); continue
            step, lfc = d["step"], d["lfc"]
            data = [lfc[step == k] for k in steps]
            ax.boxplot([x if len(x) else [np.nan] for x in data],
                       positions=steps, widths=.6, showfliers=False)
            ax.axhline(0, color="grey", lw=.8, ls=":")
            ax.set_title(f"{exp} / {source}\nSpearman ρ={d['rho']:.2f}", fontsize=9)
            ax.set_xticks(steps)
            if r == nr - 1:
                ax.set_xlabel("binarized signed step\n(−2 full down … +2 full up)", fontsize=8)
            if cc == 0:
                ax.set_ylabel("DESeq2 log2FC", fontsize=9)
    fig.suptitle(f"[{ds.name}] Magnitude concordance @ ζ={zeta}: bigger binarized jump ⇒ "
                 "bigger log2FC ⇒ corroborates NaN as the middle rung.", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(ds.out / "fig_magnitude_concordance.png", dpi=130)
    plt.close(fig)


def plot_deg_only(ds: Dataset, focus: dict, zeta: float):
    """3x2: how binarization classifies DESeq2 DEGs ONLY (NS row dropped).

    Cols = true DEG direction {Down, Up}; rows = binarization {Down, NoChg, Up}.
    Column-normalized (each DEG direction sums to 100%): the matching cell is
    RECALL, the NoChg row is the MISS/abstention, the opposite-direction cell is
    the SIGN FLIP. No precision/NS axis here by construction.
    """
    nr, nc = len(ds.exps), len(ds.sources)
    fig, axes = plt.subplots(nr, nc, figsize=(3.6 * nc, 3.4 * nr), squeeze=False)
    truth_lbl = ["Down", "Up"]                       # DESeq2 DEGs only
    for r, exp in enumerate(ds.exps):
        for cc, source in enumerate(ds.sources):
            ax = axes[r, cc]
            d = focus.get((source, exp))
            if d is None:
                ax.axis("off"); continue
            M = d["O"][[DOWN, UP], :].T               # (pred 3) x (truth 2: Down,Up)
            col = M.sum(0)
            frac = np.divide(M, col, out=np.zeros_like(M), where=col > 0)
            ax.imshow(frac, cmap="Greens", vmin=0, vmax=1, aspect="auto")
            for pi in range(3):
                for ti in range(2):
                    correct = (pi == DOWN and ti == 0) or (pi == UP and ti == 1)
                    flip = (pi == UP and ti == 0) or (pi == DOWN and ti == 1)
                    color = "navy" if correct else ("crimson" if flip else "0.25")
                    ax.text(ti, pi, f"{int(M[pi, ti])}\n{frac[pi, ti]*100:.0f}%",
                            ha="center", va="center", color=color, fontsize=9,
                            fontweight="bold" if (correct or flip) else "normal")
            ax.set_xticks(range(2)); ax.set_xticklabels(truth_lbl, fontsize=8)
            ax.set_yticks(range(3)); ax.set_yticklabels(PRED_LBL, fontsize=8)
            ax.set_title(f"{exp} / {source}", fontsize=9)
            if r == nr - 1:
                ax.set_xlabel("DESeq2 DEG direction", fontsize=8)
            if cc == 0:
                ax.set_ylabel("binarization", fontsize=8)
    fig.suptitle(f"[{ds.name}] Binarization of DESeq2 DEGs only @ ζ={zeta} (NS dropped, "
                 "col-normalized). navy=recovered (recall), grey=missed (NoChg), red=sign flip.",
                 fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(ds.out / "fig_confusion_deg_only.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--cell", choices=["podocyte", "pec"], default="podocyte")
    ap.add_argument("--focus-zeta", type=float, default=0.10,
                    help="ζ for the heatmap & magnitude figures (sweep runs all ζ).")
    ap.add_argument("--padj-deg", type=float, default=PADJ_DEG,
                    help="DESeq2 padj cutoff for a DEG (default 0.005).")
    ap.add_argument("--lfc-deg", type=float, default=LFC_DEG,
                    help="DESeq2 |log2FC| cutoff for a DEG (default 1.5).")
    args = ap.parse_args()
    if not any(abs(args.focus_zeta - z) < 1e-9 for z in ZETAS):
        sys.exit(f"--focus-zeta {args.focus_zeta} not in swept ZETAS={ZETAS}")
    PADJ_DEG, LFC_DEG = args.padj_deg, args.lfc_deg   # rebind module globals
    run(get_dataset(args.cell), args.focus_zeta)
