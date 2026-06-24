#!/usr/bin/env python
"""
Per-experiment density plots of log2 read counts for both cell types
(podocyte and PEC), comparing three normalization branches side by side:

    1. Raw counts                      -> log2(count + 1)
    2. ComBat-seq + qnorm (NORDic)     -> ComBat-seq counts, then NORDic's
                                          quantile normalization (qnorm.quantile_
                                          normalize, axis=1), then log2(count + 1).
                                          This is exactly what NORDic ingests
                                          before binarization, so all samples end
                                          up with an identical distribution.
    3. UQ + ComBat                     -> Upper-Quartile scaling -> log2(x+pseudo)
                                          -> ComBat (sva). Values are already on a
                                          log2 scale (Johnson & Krishnan 2022).

Each panel overlays one kernel-density curve per sample, coloured by
experimental group (blue = control, red = perturbed), so the plot shows the
relative distribution of counts in each group under each normalization.

To mirror what NORDic actually ingests, the count-scale branches (raw,
ComBat-seq) get the pipeline's per-experiment filters applied BEFORE the
transform:
  * all-zero filter (``orchestration._filter_low_expression`` allzero mode,
    ``min_mean_count=0``): drop genes with zero counts across all of that
    experiment's samples. This removes the zero-ties so qnorm equalizes the
    per-sample distributions, as it does in the real pipeline.
  * ComBat-seq overcorrection artifacts (a handful of genes blown up to ~10^9
    counts, e.g. C14orf132/PARCC NAT8L) are dropped (max count > 1e8) so they
    don't contaminate the qnorm reference; they are not used downstream.

Unexpressed genes (count == 0, or the log2 pseudocount floor for UQ+ComBat) are
also dropped per sample so the curves reflect the distribution of expressed genes.
"""
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import gaussian_kde
from qnorm import quantile_normalize  # same package/call NORDic uses

DATA = Path("/projects/mending/Raul/GlomerulusNetwork/data")

META_ROWS = {"annotation", "perturbed", "perturbation", "cell_line", "sigid"}
GROUP_COLORS = {"1": "#2c6fbb", "2": "#c0392b"}  # control / perturbed

# Per cell type: experiment id -> split file name (identical across branches)
PODOCYTE_EXPS = {
    "GSE114987_LATS2": "GSE114987_LATS2.csv",
    "GSE151484_RARRES1_OE": "GSE151484_RARRES1_OE.csv",
    "GSE280773_GPR124": "GSE280773_GPR124.csv",
    "NGS21-103_PARCC": "NGS21-103_PARCC.csv",
}
PEC_EXPS = {
    "NGS23-014_PEC_EGFR_OE": "NGS23-014_PEC_EGFR_OE.csv",
    "Rat_PEC_TGFB1_OE": "Rat_PEC_TGFB1_OE.csv",
}

# ComBat-seq overcorrection genes exceed this; real RNA-seq counts stay far below
# (max non-artifact ~6e5). Dropped before qnorm to match downstream usage.
ARTIFACT_CEILING = 1e8

# Branch definitions: (column title, subdir key, transform, xlabel, count_scale)
#   transform in {"log2p1", "qnorm_log2p1", "as_is"}
#   count_scale=True -> apply the pipeline's per-experiment count filters first
BRANCHES = [
    ("Raw counts", "raw_counts_split", "log2p1", "log2(read count + 1)", True),
    ("ComBat-seq + qnorm (NORDic input)", "combatseq_counts", "qnorm_log2p1",
     "log2(qnorm count + 1)", True),
    ("UQ + ComBat", "uq_combat_counts_split", "as_is",
     "log2 normalized expression", False),
]

CELLS = {
    "podocyte": {"base": DATA / "podocyte_data", "experiments": PODOCYTE_EXPS,
                 "out_dir": DATA / "podocyte_data/qc_plots", "title": "Podocyte",
                 "pkn": DATA / "podocyte_data/network_pkn_w_podocyte_genesets.tsv"},
    "pec": {"base": DATA / "pec_data", "experiments": PEC_EXPS,
            "out_dir": DATA / "pec_data/qc", "title": "PEC",
            "pkn": DATA / "pec_data/network_pkn_w_pec_genesets.tsv"},
}


def pkn_nodes(path):
    """Node (gene) set of a source PKN edge list = base PKN + PVR
    (Perturbed/Validation/Readout) genes."""
    df = pd.read_csv(path, sep="\t")
    return set(df["preferredName_A"].astype(str)) | set(df["preferredName_B"].astype(str))


def load_meta(path):
    """Read group annotation from a metadata-bearing file (raw split).
    Return (annotation Series indexed by sample), (group value -> label)."""
    df = pd.read_csv(path, index_col=0, low_memory=False, nrows=6)
    ann = df.loc["annotation"].astype(str)
    perturbed = df.loc["perturbed"].astype(str)
    perturbation = df.loc["perturbation"].astype(str)
    labels = {}
    for s in df.columns:
        g = ann[s]
        if g in labels:
            continue
        pg, pn = perturbed[s], perturbation[s]
        if pg in ("None", "nan", "") or pn in ("None", "control", "nan", ""):
            labels[g] = "Control"
        else:
            labels[g] = f"{pg} {pn}"
    return ann, labels


def load_matrix(path):
    """Read a split count file (with or without metadata rows) as a numeric
    genes x samples matrix."""
    df = pd.read_csv(path, index_col=0, low_memory=False)
    df = df.loc[~df.index.isin(META_ROWS)]
    return df.apply(pd.to_numeric, errors="coerce").dropna(how="any")


def filter_counts(counts):
    """Per-experiment pipeline filters on a count-scale matrix, in pipeline order:
    drop all-zero genes (NORDic allzero mode), then drop ComBat-seq overcorrection
    artifacts (max count > ARTIFACT_CEILING)."""
    counts = counts.loc[counts.sum(axis=1) > 0]
    counts = counts.loc[counts.max(axis=1) <= ARTIFACT_CEILING]
    return counts


def transform(counts, kind):
    """Apply the branch transform and return (log2-scale matrix, floor value).
    Genes at/below `floor` are treated as unexpressed and dropped per sample."""
    if kind == "log2p1":
        return np.log2(counts.astype(float) + 1.0), 0.0
    if kind == "qnorm_log2p1":
        qn = quantile_normalize(counts.astype(float), axis=1)
        return np.log2(qn + 1.0), 0.0
    if kind == "as_is":  # already log2 (UQ+ComBat), floor = pseudocount mode
        m = counts.astype(float)
        vals = m.values.ravel()
        uniq, cnt = np.unique(vals, return_counts=True)
        floor = float(uniq[np.argmax(cnt)])  # most frequent value = pseudo floor
        # per-experiment all-zero equivalent: drop genes at the floor in ALL
        # samples (never expressed above floor here), matching the count branches.
        m = m.loc[m.max(axis=1) > floor + 1e-9]
        return m, floor
    raise ValueError(kind)


def compute_exp_panels(cell_cfg, exp_id, gene_subset=None):
    """Compute the per-sample expressed-value arrays for one experiment.

    All three branches are restricted to the SAME gene set (the intersection of
    the branches' genes, optionally further restricted to ``gene_subset`` e.g.
    base-PKN + PVR genes); each branch is still transformed/qnorm'd on its own
    full matrix first, so qnorm sees every gene NORDic would. The per-branch
    ``floor`` (0 for counts, pseudocount mode for UQ+ComBat) drives the
    expressed-gene filter and is kept per branch even when axes are shared.

    Returns (labels, [panel dicts]) where each panel dict has:
        ctitle, xlabel, floor, n_genes, samples=[(color, vals_array), ...]
    """
    fname = cell_cfg["experiments"][exp_id]
    ann, labels = load_meta(cell_cfg["base"] / "raw_counts_split" / fname)

    branches = []
    for ctitle, subdir, kind, xlabel, count_scale in BRANCHES:
        counts = load_matrix(cell_cfg["base"] / subdir / fname)
        if count_scale:
            counts = filter_counts(counts)
        log2, floor = transform(counts, kind)  # qnorm computed on full matrix
        branches.append((ctitle, xlabel, log2, floor))

    common = set(branches[0][2].index)
    for _, _, log2, _ in branches[1:]:
        common &= set(log2.index)
    if gene_subset is not None:
        common &= set(gene_subset)
    common = [g for g in branches[0][2].index if g in common]  # stable order

    panels = []
    for ctitle, xlabel, log2, floor in branches:
        sub = log2.loc[common]
        samples = []
        for s in sub.columns:
            vals = sub[s].values
            vals = vals[vals > floor + 1e-6]  # expressed genes only
            if vals.size < 5 or np.allclose(vals, vals[0]):
                continue
            samples.append((GROUP_COLORS.get(ann[s], "#555"), vals))
        panels.append(dict(ctitle=ctitle, xlabel=xlabel, floor=floor,
                           n_genes=len(common), samples=samples))
    return labels, panels


def _draw_panel(ax, panel, labels, grid, xlo, xhi, ymax, curves=None):
    """Plot one branch panel. ``curves`` (precomputed KDE y-arrays) are used if
    given, else KDEs are evaluated on ``grid``. ``ymax``=None -> autoscale y."""
    if curves is None:
        curves = [(c, gaussian_kde(v)(grid)) for c, v in panel["samples"]]
    for color, y in curves:
        ax.plot(grid, y, color=color, lw=1.3, alpha=0.75)
    ax.set_title(f"{panel['ctitle']}\n({panel['n_genes']:,} genes)", fontsize=9)
    ax.set_xlabel(panel["xlabel"], fontsize=8)
    ax.set_ylabel("density", fontsize=8)
    ax.tick_params(labelsize=7)
    ax.set_xlim(xlo, xhi)
    if ymax is not None:
        ax.set_ylim(0, ymax)
    handles = [Line2D([0], [0], color=GROUP_COLORS.get(g, "#555"), lw=2,
                      label=labels[g]) for g in sorted(labels)]
    ax.legend(handles=handles, fontsize=7, frameon=False, loc="upper right")


def draw_composite(cfg, exp_panels, tag, scope_label, grid, xlo, xhi, ymax):
    """Composite grid (rows=experiments, cols=branches) with SHARED axes."""
    n = len(exp_panels)
    fig, axes = plt.subplots(n, 3, figsize=(15, 3.1 * n), squeeze=False)
    for row, (exp_id, labels, panels) in enumerate(exp_panels):
        for col, panel in enumerate(panels):
            _draw_panel(axes[row][col], panel, labels, grid, xlo, xhi, ymax,
                        curves=panel["curves"])
        axes[row][0].set_ylabel(f"{exp_id}\ndensity", fontsize=8)
    fig.suptitle(
        f"{cfg['title']}: log2 read-count density by group ({scope_label}) "
        f"— raw vs ComBat-seq+qnorm (NORDic) vs UQ+ComBat  [shared axes]",
        fontsize=13)
    fig.tight_layout(rect=[0, 0, 1, 0.985])
    out = cfg["out_dir"] / f"density_log2counts_norm{tag}_comparison.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"  wrote {out}")


def draw_standalone(cfg, exp_id, labels, panels, tag, scope_label):
    """Per-experiment figure with PER-PANEL axes (not shared)."""
    f2, a2 = plt.subplots(1, 3, figsize=(15, 3.8))
    for col, panel in enumerate(panels):
        xlo = panel["floor"]
        xhi = max((v.max() for _, v in panel["samples"]), default=xlo + 1) * 1.01
        grid = np.linspace(xlo, xhi, 512)
        _draw_panel(a2[col], panel, labels, grid, xlo, xhi, ymax=None)
    f2.suptitle(f"{cfg['title']} — {exp_id}: log2 read-count density by group "
                f"({scope_label})", fontsize=12)
    f2.tight_layout(rect=[0, 0, 1, 0.93])
    out2 = cfg["out_dir"] / f"density_log2counts_norm{tag}_{exp_id}.png"
    f2.savefig(out2, dpi=150)
    plt.close(f2)
    print(f"  wrote {out2}")


def main():
    scopes = [
        ("", "all genes", lambda cfg: None),
        ("_PKN", "base PKN + PVR genes", lambda cfg: pkn_nodes(cfg["pkn"])),
    ]
    for tag, scope_label, gene_subset_fn in scopes:
        print(f"[scope: {scope_label or 'all genes'}]")
        # Phase 1: compute every panel's curves for both cells / all experiments.
        data = {}
        for name, cfg in CELLS.items():
            cfg["out_dir"].mkdir(parents=True, exist_ok=True)
            gs = gene_subset_fn(cfg)
            data[name] = [(exp, *compute_exp_panels(cfg, exp, gs))
                          for exp in cfg["experiments"]]

        # Shared axes across the composite panels of BOTH cells (this scope).
        all_panels = [p for name in data for (_, _, panels) in data[name]
                      for p in panels]
        xlo = min(p["floor"] for p in all_panels)
        xhi = max(v.max() for p in all_panels for _, v in p["samples"]) * 1.01
        grid = np.linspace(xlo, xhi, 512)
        ymax = 0.0
        for p in all_panels:  # precompute curves once; track global peak density
            p["curves"] = [(c, gaussian_kde(v)(grid)) for c, v in p["samples"]]
            ymax = max([ymax] + [y.max() for _, y in p["curves"]])
        ymax *= 1.05

        # Phase 2: composites use shared axes; standalones use per-panel axes.
        for name, cfg in CELLS.items():
            exp_panels = [(exp, labels, panels) for exp, labels, panels in data[name]]
            draw_composite(cfg, exp_panels, tag, scope_label, grid, xlo, xhi, ymax)
            for exp, labels, panels in exp_panels:
                draw_standalone(cfg, exp, labels, panels, tag, scope_label)


if __name__ == "__main__":
    main()
