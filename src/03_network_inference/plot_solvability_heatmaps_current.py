#!/usr/bin/env python3
"""Regenerate the publication solvability heatmaps on the CURRENT (regenerated) PKN.

Reproduces the layout of the original `solvability_heatmap_postfix.png` (POD) and
`solvability_heatmap_pec.png` (PEC), but reads the current condor-sweep results and
stamps the *current* PKN edge counts (read live from the filtered_network tsv files)
into the panel titles. No NORDic re-run — the sweep outcomes already exist.

POD : raw vs ComBat-seq, both Fisher FDR005 per-exp PKN.
PEC : raw Fisher FDR=0.05 vs FDR=0.10 per-exp PKN.

Outputs (PNG, 300 dpi):
  data/podocyte_data/solvability_heatmap_pod_current.png
  data/pec_data/solvability_heatmap_pec_current.png
"""
from __future__ import annotations

import glob
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.transforms as mtransforms
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

REPO = Path("/import/pr_mending/Raul/GlomerulusNetwork")
SWEEP_BASE = Path("/users/biocomp/duran/src/condor_sweep/sweep_jobs")

# The sweeps enumerate STRING 0.5 AND 0.6, but with a pre-supplied all-directed PKN
# the STRING-score filter is a no-op: where both scores ran, outcomes are identical
# (353/353 POD cells; PEC's lone mismatch is a transient s=0.5 ERROR that s=0.6 proves
# is SUCCESS). So we POOL both scores per cell, preferring a definitive outcome
# (SUCCESS/NO_SOLUTION) over a transient ERROR — the figure remains the STRING=0.5 result.
_DEFINITIVE = {"SUCCESS", "NO_SOLUTION", "DEGENERATE"}


def _priority(outcome):
    if outcome in _DEFINITIVE:
        return 2
    if outcome:  # ERROR / TIMEOUT / ...
        return 1
    return 0     # not run

# category codes -> colour (matches the original figures' legend)
NOT_RUN, SUCCESS, NO_SOL, ERROR = 0, 1, 2, 3
CMAP = ListedColormap(["#e8e8e8", "#2ca02c", "#c0392b", "#7f8c8d"])
OUTCOME_CODE = {
    "SUCCESS": SUCCESS,
    "NO_SOLUTION": NO_SOL,
    "ERROR": ERROR, "TIMEOUT": ERROR, "GROUNDING_TIMEOUT": ERROR,
    "CLASP_OVERFLOW": ERROR, "MEMORY_EXCEEDED": ERROR,
}
LEGEND = [
    Patch(facecolor="#2ca02c", edgecolor="k", label="SUCCESS"),
    Patch(facecolor="#c0392b", edgecolor="k", label="NO SOLUTION"),
    Patch(facecolor="#7f8c8d", edgecolor="k", label="ERROR"),
    Patch(facecolor="#e8e8e8", edgecolor="k", label="Not run yet"),
]


def n_edges(tsv: str) -> int:
    with open(REPO / tsv) as fh:
        return sum(1 for _ in fh) - 1  # minus header


def fmt_thr(t: float) -> str:
    return f"{t:g}"


def load_sweep(name: str) -> dict:
    """Return {combo_tuple: {threshold: outcome}} keyed by the exp_names tuple."""
    out: dict = {}
    for rf in glob.glob(str(SWEEP_BASE / name / "results" / "*.json")):
        r = json.load(open(rf))
        p = r.get("params", {})
        combo = tuple(p.get("exp_names") or [])
        t = p.get("bin_threshold")
        o = r.get("outcome")
        cell = out.setdefault(combo, {})
        if _priority(o) > _priority(cell.get(t)):  # pool across STRING scores
            cell[t] = o
    return out


def panel_matrix(sweep, combos, thresholds):
    mat = np.full((len(combos), len(thresholds)), NOT_RUN, dtype=int)
    for i, combo in enumerate(combos):
        oc = sweep.get(combo, {})
        for j, t in enumerate(thresholds):
            if t in oc:
                mat[i, j] = OUTCOME_CODE.get(oc[t], NOT_RUN)
    return mat


def draw(fig_cfg):
    left, right = fig_cfg["panels"]
    sw_l, sw_r = load_sweep(left["sweep"]), load_sweep(right["sweep"])

    # union of combos across both panels, ordered by (-size, exp-priority)
    prio = {e: k for k, e in enumerate(fig_cfg["exp_order"])}
    combos = sorted(
        set(sw_l) | set(sw_r),
        key=lambda c: (-len(c), tuple(prio.get(e, 99) for e in c)),
    )
    thresholds = fig_cfg["thresholds"]
    row_labels = [" + ".join(fig_cfg["labels"][e] for e in c) for c in combos]
    sizes = [len(c) for c in combos]

    fig, axes = plt.subplots(1, 2, figsize=fig_cfg["figsize"], sharey=True)
    for ax, panel, sw in ((axes[0], left, sw_l), (axes[1], right, sw_r)):
        mat = panel_matrix(sw, combos, thresholds)
        ax.imshow(mat, aspect="auto", cmap=CMAP, vmin=0, vmax=3,
                  interpolation="nearest")
        # white cell gridlines
        ax.set_xticks(np.arange(-0.5, len(thresholds), 1), minor=True)
        ax.set_yticks(np.arange(-0.5, len(combos), 1), minor=True)
        ax.grid(which="minor", color="white", linewidth=1.5)
        ax.tick_params(which="minor", length=0)
        # black separators between combo-size groups
        for i in range(1, len(combos)):
            if sizes[i] != sizes[i - 1]:
                ax.axhline(i - 0.5, color="black", linewidth=2.2)
        ax.set_xticks(range(len(thresholds)))
        ax.set_xticklabels([fmt_thr(t) for t in thresholds], rotation=45,
                           ha="right", fontsize=8)
        ax.set_xlabel(r"Threshold ($\zeta$)", fontsize=10)
        edges = n_edges(panel["network"])
        ax.set_title(f"{panel['title']}\n{panel['sub']} ({edges:,} edges)",
                     fontsize=10, fontweight="bold")

    axes[0].set_yticks(range(len(combos)))
    axes[0].set_yticklabels(row_labels, fontsize=8, family="monospace")

    fig.suptitle(fig_cfg["suptitle"], fontsize=13, fontweight="bold", y=1.02)
    fig.legend(handles=LEGEND, loc="lower center", ncol=4, frameon=False,
               bbox_to_anchor=(0.5, -0.06), fontsize=10)
    fig.tight_layout(rect=(0.04, 0.02, 1, 1))

    # combo-size group labels, placed just left of the (now-positioned) row
    # labels by measuring their actual rendered extent — robust to label length.
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    union = mtransforms.Bbox.union(
        [lbl.get_window_extent(rend) for lbl in axes[0].get_yticklabels()])
    x_fig = fig.transFigure.inverted().transform((union.x0, 0))[0] - 0.012
    blend = mtransforms.blended_transform_factory(fig.transFigure, axes[0].transData)
    seen = {}
    for i, s in enumerate(sizes):
        seen.setdefault(s, []).append(i)
    for s, idx in seen.items():
        ymid = (min(idx) + max(idx)) / 2
        axes[0].text(x_fig, ymid, f"{s}-exp", transform=blend, rotation=90,
                     va="center", ha="center", fontsize=11, fontweight="bold")

    out = REPO / fig_cfg["out"]
    fig.savefig(out, dpi=300, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)
    print(f"wrote {out}")


FIGURES = [
    dict(
        out="data/podocyte_data/solvability_heatmap_pod_current.png",
        suptitle="NORDic Solvability — STRING=0.5, per-experiment binarization\n"
                 "limit=100 · connected=true · maxclause=3",
        figsize=(11, 8),
        grouplabel_x=-0.38,
        exp_order=["GPR124_OE", "LATS2_OE", "RARRES1_OE", "VASN_KD"],
        labels={"GPR124_OE": "GPR124", "LATS2_OE": "LATS2",
                "RARRES1_OE": "RARRES1", "VASN_KD": "VASN"},
        thresholds=[0.01, 0.025, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5],
        panels=[
            dict(sweep="rawcounts_perexp_allzero_limit100",
                 network="data/podocyte_data/filtered_network_rawcounts_perexp_FDR005.tsv",
                 title="Raw counts", sub="Fisher FDR005 PKN"),
            dict(sweep="combatseq_perexp_allzero_limit100",
                 network="data/podocyte_data/filtered_network_combatseq_perexp_FDR005.tsv",
                 title="ComBat-seq counts", sub="Fisher FDR005 PKN"),
        ],
    ),
    dict(
        out="data/pec_data/solvability_heatmap_pec_current.png",
        suptitle="PEC NORDic Solvability — STRING=0.5, per-experiment binarization\n"
                 "limit=100 · connected=true · maxclause=3",
        figsize=(11, 3.6),
        grouplabel_x=-0.30,
        exp_order=["PEC_EGFR_OE", "PEC_TGFB1_OE"],
        labels={"PEC_EGFR_OE": "EGFR (mouse)", "PEC_TGFB1_OE": "TGFB1 (rat)"},
        thresholds=[0.01, 0.025, 0.05, 0.075, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5],
        panels=[
            dict(sweep="pec_raw_perexp_allzero_limit100",
                 network="data/pec_data/filtered_network_raw_perexp_FDR005.tsv",
                 title="PEC raw counts", sub="Fisher FDR005 PKN"),
            dict(sweep="pec_combatseq_perexp_allzero_limit100",
                 network="data/pec_data/filtered_network_combatseq_perexp_FDR005.tsv",
                 title="PEC ComBat-seq counts", sub="Fisher FDR005 PKN"),
        ],
    ),
]

if __name__ == "__main__":
    for cfg in FIGURES:
        draw(cfg)
