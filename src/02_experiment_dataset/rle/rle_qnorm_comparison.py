"""RLE (Relative Log Expression) comparison: per-experiment vs pooled qnorm.

Goal
----
Visualise how the *grouping* of NORDic's quantile normalization changes the
cross-experiment batch structure of the data that is then fed to binarization.

NORDic's ``binarize_experiments`` (UTILS/utils_state.py) does, per call:

    qnorm(data, axis=1)  ->  per-gene min-max [0,1]  ->  zeta threshold {0,1,NaN}

The *only* difference between the pipeline's two binarization modes is the matrix
that ``qnorm`` sees (orchestration.py ``_binarize_per_exp`` vs ``_binarize_pooled``):

  * per-exp : each experiment's samples are quantile-normalised *among themselves*
              -> the qnorm reference distribution is rebuilt inside each experiment.
  * pooled  : all experiments' samples are outer-joined and quantile-normalised
              *together* -> one global reference distribution shared by everybody.

qnorm forces every sample (column) onto that reference distribution, so the choice
of reference is exactly what an RLE plot exposes.

Datasets
--------
  * Podocyte : ComBat-seq counts (already batch-corrected) -> qnorm
  * PEC      : raw counts (no batch correction)            -> qnorm

For each we draw three stacked RLE panels: input (no qnorm), per-exp qnorm,
pooled qnorm. We also quantify the downstream binarization consequence
(determinate-call rate per experiment) at representative zeta values.

RLE definition (Gandolfo & Speed 2018): for log2(x+1) values, subtract each
gene's median across *all* samples; box-plot the residuals per sample. A well
cross-comparable dataset has every box centred on 0 with matched IQR; residual
batch shows up as boxes shifted off 0 / with different spread.
"""

from __future__ import annotations

import argparse
import json
import sys
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from NORDic.UTILS.utils_state import binarize_experiments, quantile_normalize

REPO = Path("/projects/mending/Raul/GlomerulusNetwork")
CONF_DIR = REPO / "src/02_experiment_dataset/norm_pipeline"
OUT_DIR = Path(__file__).resolve().parent / "plots"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# zeta values to quantify the binarization consequence at.
ZETAS = [0.05, 0.25]

DATASETS = {
    "podocyte": {
        "label": "Podocyte",
        "config": CONF_DIR / "experiments_config.json",
        "mode_key": "combatseq_split",
        "split_dir": REPO / "data/podocyte_data/combatseq_counts",
        "input_name": "ComBat-seq",
        # optional: prepend an RLE panel on raw counts (before ComBat-seq).
        "raw_split_dir": REPO / "data/podocyte_data/raw_counts_split",
    },
    "pec": {
        "label": "PEC  (raw counts)",
        "config": CONF_DIR / "experiments_config_pec.json",
        "mode_key": "split",
        "split_dir": REPO / "data/pec_data/raw_counts_split",
        "input_name": "raw",
    },
}


# --------------------------------------------------------------------------- #
# Loading
# --------------------------------------------------------------------------- #
def load_experiments(ds: dict, split_dir: Path | None = None):
    """Return list of (exp_id, count_df[genes x its samples], sample_list).

    Each matrix is float, restricted to ctrl+treat columns, and all-zero
    filtered (drop genes 0 across *that experiment's* samples) — exactly the
    per-experiment step orchestration.py applies before qnorm in both modes.

    ``split_dir`` overrides the dataset's default counts directory (used to load
    the raw-counts split with the same experiment definitions).
    """
    cfg = json.loads(ds["config"].read_text())
    exps = cfg[ds["mode_key"]]["experiments"]
    split_dir = split_dir or ds["split_dir"]
    out = []
    for e in exps:
        path = split_dir / e["fname"]
        df = pd.read_csv(path, index_col=0).apply(pd.to_numeric, errors="coerce")
        cols = list(e["ctrl"]) + list(e["treat"])
        missing = [c for c in cols if c not in df.columns]
        if missing:
            raise ValueError(f"{e['id']}: missing columns {missing} in {path.name}")
        df = df[cols].astype(float)
        # all-zero filter (orchestration._filter_low_expression, min_mean_count=0)
        df = df.loc[df.sum(axis=1) > 0]
        out.append((e["id"], df, cols))
    return out


# --------------------------------------------------------------------------- #
# Normalization variants (faithful to orchestration.py)
# --------------------------------------------------------------------------- #
def build_variants(experiments):
    """Return dict stage -> joined (genes x all-samples) matrix.

    input      : per-exp matrices outer-joined, NO qnorm.
    perexp     : qnorm each experiment's block separately, then outer-join.
    pooled     : outer-join, then ONE qnorm over the whole matrix.
    """
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # qnorm int->float FutureWarning
        raw_blocks = [df for _, df, _ in experiments]
        input_join = pd.concat(raw_blocks, axis=1, join="outer")

        perexp_blocks = [quantile_normalize(df, njobs=1) for _, df, _ in experiments]
        perexp_join = pd.concat(perexp_blocks, axis=1, join="outer")

        pooled_join = quantile_normalize(input_join, njobs=1)

    return {"input": input_join, "perexp": perexp_join, "pooled": pooled_join}


def join_input(experiments) -> pd.DataFrame:
    """Outer-join per-experiment matrices, no qnorm (a 'starting point' panel)."""
    return pd.concat([df for _, df, _ in experiments], axis=1, join="outer")


def rle(mat: pd.DataFrame) -> pd.DataFrame:
    """log2(x+1), then subtract each gene's median across all samples."""
    logm = np.log2(mat + 1.0)
    return logm.sub(logm.median(axis=1, skipna=True), axis=0)


# --------------------------------------------------------------------------- #
# Binarization consequence
# --------------------------------------------------------------------------- #
def binarization_table(experiments, ds_key: str) -> pd.DataFrame:
    """Determinate-call rate per experiment under per-exp vs pooled qnorm.

    zeta (threshold) is held fixed; only the qnorm grouping changes. Shows that
    the *binarization output* moves even though the threshold number does not.
    """
    rows = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        # pooled binary computed once over the joined matrix per zeta
        input_join = pd.concat([df for _, df, _ in experiments], axis=1, join="outer")
        for z in ZETAS:
            pooled_bin = binarize_experiments(input_join.astype(float), thres=z)
            for exp_id, df, cols in experiments:
                pe = binarize_experiments(df.astype(float), thres=z)
                pe_det = pe.notna().to_numpy().mean() * 100
                pl_block = pooled_bin[cols].reindex(df.index)
                pl_det = pl_block.notna().to_numpy().mean() * 100
                rows.append(
                    {
                        "dataset": ds_key,
                        "experiment": exp_id,
                        "zeta": z,
                        "perexp_determinate_%": round(pe_det, 1),
                        "pooled_determinate_%": round(pl_det, 1),
                        "delta_pp": round(pl_det - pe_det, 1),
                    }
                )
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- #
# Plotting
# --------------------------------------------------------------------------- #
def plot_dataset(ds_key: str, ds: dict, experiments, panels,
                 gene_subset=None, gene_label="union"):
    """panels: ordered list of (title, matrix[genes x samples]) for each RLE row.

    ``gene_subset`` (if given) restricts every panel to a common feature set
    (genes present in all experiments) — the standard RLE assumption and the
    binarization-relevant view; ``gene_label`` annotates the figure title.
    """
    # ordered samples + per-sample experiment id (preserve experiment blocks)
    sample_order, sample_exp, exp_ids = [], {}, []
    for exp_id, _df, cols in experiments:
        exp_ids.append(exp_id)
        for c in cols:
            sample_order.append(c)
            sample_exp[c] = exp_id

    cmap = plt.get_cmap("tab10")
    exp_color = {e: cmap(i % 10) for i, e in enumerate(exp_ids)}

    def short(name: str) -> str:
        return name.replace("_count", "")

    n = len(panels)
    fig, axes = plt.subplots(
        n, 1, figsize=(max(8, 0.42 * len(sample_order) + 3), 3.3 * n + 1),
        sharex=True,
    )
    if n == 1:
        axes = [axes]

    for ax, (title, matrix) in zip(axes, panels):
        m = matrix if gene_subset is None else matrix.reindex(gene_subset)
        r = rle(m)[sample_order]
        data = [r[c].dropna().to_numpy() for c in sample_order]
        med = np.array([np.median(d) for d in data])

        bp = ax.boxplot(
            data, positions=range(len(sample_order)), widths=0.62,
            showfliers=False, patch_artist=True,
            medianprops=dict(color="black", linewidth=1.1),
            whiskerprops=dict(color="0.4"), capprops=dict(color="0.4"),
        )
        for patch, c in zip(bp["boxes"], sample_order):
            patch.set_facecolor(exp_color[sample_exp[c]])
            patch.set_alpha(0.75)
            patch.set_edgecolor("0.3")
        ax.axhline(0, color="red", lw=1.0, ls="--", alpha=0.7)

        # experiment separators
        start = 0
        for exp_id, _df, cols in experiments:
            end = start + len(cols)
            if start > 0:
                ax.axvline(start - 0.5, color="0.5", lw=0.8, ls=":")
            start = end
        ax.set_ylabel("RLE\n(log2 dev. from gene median)")
        ax.set_title(
            f"{title}    [per-sample median spread = {med.max() - med.min():.2f}]",
            fontsize=10, loc="left",
        )
        ax.grid(axis="y", alpha=0.25)

    # x tick labels on bottom panel
    axes[-1].set_xticks(range(len(sample_order)))
    axes[-1].set_xticklabels([short(c) for c in sample_order], rotation=90, fontsize=7)
    axes[-1].set_xlim(-0.7, len(sample_order) - 0.3)

    # experiment legend
    handles = [
        plt.Line2D([0], [0], marker="s", color="w",
                   markerfacecolor=exp_color[e], markersize=11, label=e)
        for e in exp_ids
    ]
    axes[0].legend(handles=handles, title="experiment", loc="upper right",
                   fontsize=8, ncol=min(len(exp_ids), 4))

    gene_tag = gene_label + (f", n={len(gene_subset)}" if gene_subset is not None else "")
    fig.suptitle(
        f"RLE — {ds['label']}: per-experiment vs pooled qnorm  ({gene_tag} genes)",
        fontsize=12, fontweight="bold",
    )
    fig.tight_layout(rect=[0, 0, 1, 0.98])
    out = OUT_DIR / f"rle_qnorm_{ds_key}.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    return out


def shared_genes(*experiment_lists) -> list:
    """Genes present in ALL experiments across the given lists (intersection).

    A shared gene is fully observed (non-NaN) in every sample of the outer-joined
    matrix, so restricting RLE to it gives the standard common-feature-set view.
    """
    idx_sets = [set(df.index) for exps in experiment_lists for _, df, _ in exps]
    return sorted(set.intersection(*idx_sets))


# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--genes", choices=["shared", "union"], default="shared",
        help="RLE feature set: 'shared' = genes present in all experiments "
             "(standard RLE / binarization-relevant; default); 'union' = all "
             "genes, experiment-specific ones self-referenced (dilutes batch signal).",
    )
    args = ap.parse_args()

    bin_tables = []
    for ds_key, ds in DATASETS.items():
        print(f"\n=== {ds['label']} ===")
        experiments = load_experiments(ds)
        for exp_id, df, cols in experiments:
            print(f"  {exp_id:14s} {df.shape[0]:6d} genes x {len(cols)} samples")
        variants = build_variants(experiments)

        panels = []
        exp_lists = [experiments]
        # optional leading panel: raw counts before ComBat-seq (same samples)
        if ds.get("raw_split_dir"):
            raw_exps = load_experiments(ds, split_dir=ds["raw_split_dir"])
            exp_lists.append(raw_exps)
            panels.append(("raw counts — no qnorm  (before ComBat-seq)",
                           join_input(raw_exps)))
            input_title = f"{ds['input_name']} counts — no qnorm  (batch-corrected input)"
        else:
            input_title = f"{ds['input_name']} counts — no qnorm  (starting point)"
        panels += [
            (input_title, variants["input"]),
            ("per-experiment qnorm  (reference rebuilt inside each experiment)",
             variants["perexp"]),
            ("pooled qnorm  (one global reference across all experiments)",
             variants["pooled"]),
        ]

        subset = shared_genes(*exp_lists) if args.genes == "shared" else None
        if subset is not None:
            print(f"  RLE feature set: shared genes present in all experiments "
                  f"= {len(subset)}")
        out = plot_dataset(ds_key, ds, experiments, panels,
                           gene_subset=subset, gene_label=args.genes)
        print(f"  RLE plot -> {out}")

        tbl = binarization_table(experiments, ds_key)
        bin_tables.append(tbl)
        print("  Determinate-call rate (zeta fixed; qnorm grouping varies):")
        print(tbl.to_string(index=False))

    allbin = pd.concat(bin_tables, ignore_index=True)
    csv = OUT_DIR / "binarization_determinate_rates.csv"
    allbin.to_csv(csv, index=False)
    print(f"\nBinarization summary -> {csv}")


if __name__ == "__main__":
    sys.exit(main())
