#!/usr/bin/env python3
"""Compare PEC ComBat-seq per-experiment binarization against DESeq2 references.

For PEC the ground truth is the *existing* human-aggregated DESeq2 binarized
signature (``PARCC_DESeq2_PEC_*_results_binarized_human.csv``; 1=up, 0=down,
empty=NS). We binarize the ComBat-seq per-experiment counts with NORDic's
qnorm -> min-max -> threshold pipeline (the SAME machinery used at inference
time, via ``glomerulus.orchestration._binarize_one`` +
``glomerulus.collapse.collapse_signature``), collapse the *treated* replicates
into a per-gene signature, and compare against the DESeq2 column on the SHARED
gene intersection (no back-translation -- both live in HGNC space).

Per-experiment binarization only (pooled binarization caused unsolvability in
the podocyte work -- see memory project_unsolvability_root_cause).

We sweep binarization thresholds and report, per experiment and threshold:
  - n determinate genes (ComBat side, treated signature)
  - overlap size with the DESeq2 determinate set
  - directional agreement (fraction of overlapping genes whose up/down call matches)
  - up/down confusion counts

QC extra: overlap between the native-DEGs (MGI/RGD symbols) mapped to HGNC and
the human-aggregated DEGs, to flag sum-aggregation distortion. Native symbols
are case-folded and upper-cased as a cheap ortholog proxy (mouse/rat symbols are
typically the human symbol in title-case), which is sufficient to *quantify*
the bulk overlap without re-running the ortholog mapper.

Usage:
    uv run python src/02_experiment_dataset/binarization_comparison_pec.py
    uv run python src/02_experiment_dataset/binarization_comparison_pec.py --cell pec
"""

from __future__ import annotations

import argparse
import importlib
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from glomerulus.orchestration import _binarize_one  # noqa: E402
from glomerulus.collapse import collapse_signature  # noqa: E402
from glomerulus.nordic_format import METADATA_ROWS  # noqa: E402

# Per-cell-type config: maps --cell to (config module, data subdir).
CELL_CONFIGS = {
    "pec": ("glomerulus.configs.pec", "pec_data"),
}

THRESHOLDS = [0.5, 0.25, 0.2, 0.15, 0.1]


# -- loaders ---------------------------------------------------------------

def load_combat_exp(counts_dir: Path, cfg: dict) -> tuple[pd.DataFrame, list, list]:
    """Load a per-experiment ComBat-seq CSV (NORDic format, 5 metadata rows)."""
    path = counts_dir / cfg["file"]
    df = pd.read_csv(path, index_col=0)
    df = df.drop(index=[r for r in METADATA_ROWS if r in df.index], errors="ignore")
    df = df.apply(pd.to_numeric, errors="coerce")
    n_ctrl = cfg["n_control"]
    ctrl = list(df.columns[:n_ctrl])
    treated = list(df.columns[n_ctrl:])
    return df, ctrl, treated


def load_deseq_signature(deseq_dir: Path, fname: str, deseq_col: str) -> pd.Series:
    """Load a DESeq2 human-aggregated binarized signature (1=up,0=down,empty=NS)."""
    path = deseq_dir / fname
    df = pd.read_csv(path, index_col=0, keep_default_na=False)
    df = df.drop(index=[r for r in METADATA_ROWS if r in df.index], errors="ignore")
    col = df[deseq_col] if deseq_col in df.columns else df.iloc[:, 0]
    # map "1"->1, "0"->0, ""->NaN
    out = pd.Series(np.nan, index=col.index, dtype=float)
    out[col.astype(str) == "1"] = 1.0
    out[col.astype(str) == "0"] = 0.0
    return out


def load_native_degs(deseq_dir: Path, fname: str) -> set:
    """Load native (MGI/RGD) DESeq2 determinate gene symbols, upper-cased."""
    path = deseq_dir / fname
    if not path.exists():
        return set()
    df = pd.read_csv(path, index_col=0, keep_default_na=False)
    df = df.drop(index=[r for r in METADATA_ROWS if r in df.index], errors="ignore")
    col = df.iloc[:, 0].astype(str)
    det = df.index[col.isin(["0", "1"])]
    return {str(g).upper() for g in det}


# -- comparison ------------------------------------------------------------

def compare_signature(combat_sig: pd.Series, deseq_sig: pd.Series) -> dict:
    """Compare two {0,1,NaN} signatures on their determinate intersection."""
    c_det = combat_sig.dropna()
    d_det = deseq_sig.dropna()
    shared_genes = c_det.index.intersection(d_det.index)
    c = c_det.loc[shared_genes]
    d = d_det.loc[shared_genes]
    n_overlap = len(shared_genes)
    agree = int((c == d).sum())
    # confusion
    up_up = int(((c == 1) & (d == 1)).sum())
    down_down = int(((c == 0) & (d == 0)).sum())
    up_down = int(((c == 1) & (d == 0)).sum())
    down_up = int(((c == 0) & (d == 1)).sum())
    return {
        "combat_det": int(c_det.notna().sum()),
        "deseq_det": int(d_det.notna().sum()),
        "overlap": n_overlap,
        "agree": agree,
        "agreement_frac": (agree / n_overlap) if n_overlap else float("nan"),
        "up_up": up_up,
        "down_down": down_down,
        "up_down": up_down,
        "down_up": down_up,
    }


def run(cell: str):
    mod_name, data_sub = CELL_CONFIGS[cell]
    mod = importlib.import_module(mod_name)
    data_dir = PROJECT_ROOT / "data" / data_sub
    combat_dir = data_dir / "combatseq_counts"
    deseq_dir = PROJECT_ROOT / "data" / "PEC"

    # ---- QC: native->HGNC overlap vs human-aggregated DEGs ----
    print("=" * 78)
    print("QC: native-DEG (upper-cased) vs human-aggregated DEG overlap")
    print("=" * 78)
    for name, cfg in mod.EXPERIMENTS.items():
        human_set = set(
            load_deseq_signature(deseq_dir, cfg["deseq2_binarized"],
                                 cfg["deseq2_col"]).dropna().index
        )
        native_file = cfg["deseq2_binarized"].replace("_human.csv", ".csv")
        native_set = load_native_degs(deseq_dir, native_file)
        inter = human_set & native_set
        only_human = human_set - native_set
        only_native = native_set - human_set
        print(f"\n{name}:")
        print(f"  human-aggregated determinate DEGs: {len(human_set)}")
        print(f"  native determinate DEGs (upper):   {len(native_set)}")
        print(f"  intersection:                      {len(inter)}")
        print(f"  human-only (paralog inflation?):   {len(only_human)}")
        print(f"  native-only (lost in aggregation): {len(only_native)}")
        if native_set:
            print(f"  native recovery into human set:    "
                  f"{len(inter) / len(native_set):.1%}")

    # ---- Threshold sweep ----
    print("\n" + "=" * 78)
    print("ComBat-seq per-experiment binarization vs DESeq2 (HGNC intersection)")
    print("=" * 78)

    rows = []
    # preload combat frames + deseq sigs
    combat = {}
    deseq = {}
    for name, cfg in mod.EXPERIMENTS.items():
        combat[name] = load_combat_exp(combat_dir, cfg)
        deseq[name] = load_deseq_signature(
            deseq_dir, cfg["deseq2_binarized"], cfg["deseq2_col"]
        )

    for thres in THRESHOLDS:
        for name, cfg in mod.EXPERIMENTS.items():
            df, ctrl, treated = combat[name]
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                binary = _binarize_one(df, threshold=thres)
            treated_sig = collapse_signature(binary, treated, min_determinate=2)
            stats = compare_signature(treated_sig, deseq[name])
            rows.append({"experiment": name, "threshold": thres, **stats})

    results = pd.DataFrame(rows)

    # report per experiment
    for name in mod.EXPERIMENTS:
        sub = results[results["experiment"] == name].copy()
        print(f"\n--- {name} ---")
        cols = ["threshold", "combat_det", "deseq_det", "overlap",
                "agree", "agreement_frac", "up_up", "down_down",
                "up_down", "down_up"]
        print(sub[cols].to_string(index=False,
                                  float_format=lambda x: f"{x:.3f}"))

    # ---- choose best threshold per experiment ----
    # Two criteria reported:
    #  (a) recall-weighted: agreement_frac * overlap  (favours large overlap)
    #  (b) balanced F-like:  harmonic mean of agreement_frac and a normalized
    #      overlap (overlap / max_overlap for that experiment). Directional
    #      correctness of constraints matters for NORDic, so we PREFER (b) for
    #      the single pilot threshold; the full Phase-5 sweep tests all anyway.
    print("\n" + "=" * 78)
    print("Best threshold per experiment")
    print("=" * 78)
    results["score_recall"] = results["agreement_frac"] * results["overlap"]
    best = {}
    for name in mod.EXPERIMENTS:
        sub = results[results["experiment"] == name].copy()
        max_ov = sub["overlap"].max()
        norm_ov = sub["overlap"] / max_ov if max_ov else sub["overlap"]
        af = sub["agreement_frac"]
        sub["score_bal"] = 2 * af * norm_ov / (af + norm_ov)
        row_r = sub.loc[sub["score_recall"].idxmax()]
        row_b = sub.loc[sub["score_bal"].idxmax()]
        best[name] = float(row_b["threshold"])
        print(f"  {name}:")
        print(f"    recall-weighted best: thr={row_r['threshold']} "
              f"(agree={row_r['agreement_frac']:.1%}, overlap={int(row_r['overlap'])})")
        print(f"    BALANCED best (pick):  thr={row_b['threshold']} "
              f"(agree={row_b['agreement_frac']:.1%}, overlap={int(row_b['overlap'])}, "
              f"combat_det={int(row_b['combat_det'])})")

    # ---- save ----
    out_csv = data_dir / "binarization_comparison_pec.csv"
    results.to_csv(out_csv, index=False)
    print(f"\nSaved comparison CSV: {out_csv}")

    # ---- plot ----
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        exps = list(mod.EXPERIMENTS)
        fig, axes = plt.subplots(1, len(exps), figsize=(6 * len(exps), 5))
        if len(exps) == 1:
            axes = [axes]
        for ax, name in zip(axes, exps):
            sub = results[results["experiment"] == name].sort_values("threshold")
            ax2 = ax.twinx()
            l1 = ax.plot(sub["threshold"], sub["agreement_frac"], "b-o",
                         label="agreement frac")
            l2 = ax2.plot(sub["threshold"], sub["overlap"], "r-s",
                          label="overlap (genes)")
            ax.set_xlabel("Binarization threshold")
            ax.set_ylabel("Directional agreement", color="b")
            ax2.set_ylabel("Overlap with DESeq2 (genes)", color="r")
            ax.set_title(name, fontweight="bold")
            ax.set_ylim(0, 1.05)
            ax.grid(True, alpha=0.3)
            lines = l1 + l2
            ax.legend(lines, [ln.get_label() for ln in lines], loc="lower right")
        fig.suptitle("PEC ComBat-seq binarization vs DESeq2 (per-experiment)",
                     fontweight="bold")
        fig.tight_layout()
        out_png = data_dir / "binarization_comparison_pec.png"
        fig.savefig(out_png, dpi=150, bbox_inches="tight")
        plt.close(fig)
        print(f"Saved plot: {out_png}")
    except Exception as e:  # noqa: BLE001
        print(f"Plot skipped: {e}")

    return best


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cell", choices=sorted(CELL_CONFIGS), default="pec")
    args = parser.parse_args()
    run(args.cell)


if __name__ == "__main__":
    main()
