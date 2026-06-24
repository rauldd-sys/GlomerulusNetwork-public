#!/usr/bin/env python3
"""Journal-quality solvability heatmaps for the M1 vs M2 background comparison.

Matches the house style of `plot_solvability_heatmaps_current.py`:
  - 4-category ListedColormap (green SUCCESS / red NO SOLUTION / grey ERROR /
    light-grey not-run), NO numbers inside cells.
  - Patch legend, white cell gridlines, black separators between row groups.

Two figures (Pod + PEC each):
  Fig 1  per-combo solvability on raw-FDR005 (signfix), columns = the two
         backgrounds (Created-bg M1 | NaN-bg M2). Rows = experiment combos,
         grouped by combo size.
  Fig 2  full-combo solvability across the 4 signfix networks (progression),
         columns = the two backgrounds. Rows = networks.

No NORDic re-run: reads condor-sweep result JSONs that the sweep produced.

Outputs (PNG, 300 dpi) under data/{podocyte,pec}_data/.
"""
from __future__ import annotations

import glob
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

REPO = Path("/projects/mending/Raul/GlomerulusNetwork")
SWEEP_BASE = Path("/users/biocomp/duran/src/condor_sweep/sweep_jobs")

NOT_RUN, SUCCESS, NO_SOL, ERROR, OVERFLOW = 0, 1, 2, 3, 4
CMAP = ListedColormap(["#e8e8e8", "#2ca02c", "#c0392b", "#7f8c8d", "#8e44ad"])
OUTCOME_CODE = {
    "SUCCESS": SUCCESS, "DEGENERATE": SUCCESS, "COMPLETED_NO_BNET": SUCCESS,
    "NO_SOLUTION": NO_SOL,
    "ERROR": ERROR, "TIMEOUT": ERROR, "GROUNDING_TIMEOUT": ERROR,
    # Solver could not represent the grounded program (problem too large):
    "CLASP_OVERFLOW": OVERFLOW, "CLASP_OVERFLOW_ALT": OVERFLOW,
    "MEMORY_EXCEEDED": OVERFLOW,
}
# Clasp integer-overflow ("Id out of range") is often labelled generic ERROR by
# the run classifier — detect it from the error text and recode to OVERFLOW.
_OVERFLOW_SIGNATURES = (
    "id out of range",
    "value too large for defined data type",
    "bad_alloc",
)
LEGEND = [
    Patch(facecolor="#2ca02c", edgecolor="k", label="SUCCESS"),
    Patch(facecolor="#c0392b", edgecolor="k", label="NO SOLUTION"),
    Patch(facecolor="#8e44ad", edgecolor="k", label="OVERFLOW"),
    Patch(facecolor="#7f8c8d", edgecolor="k", label="ERROR"),
    Patch(facecolor="#e8e8e8", edgecolor="k", label="Not run yet"),
]
METHOD_COLS = ["Created background\n(M1)", "NaN background\n(M2)"]

CELLS = {
    "pod": {
        "exp_order": ["GPR124_OE", "LATS2_OE", "RARRES1_OE", "VASN_KD"],
        "labels": {"GPR124_OE": "GPR124", "LATS2_OE": "LATS2",
                   "RARRES1_OE": "RARRES1", "VASN_KD": "VASN"},
        "title": "Podocyte",
        "out_dir": "data/podocyte_data",
    },
    "pec": {
        "exp_order": ["PEC_EGFR_OE", "PEC_TGFB1_OE"],
        "labels": {"PEC_EGFR_OE": "EGFR (mouse)", "PEC_TGFB1_OE": "TGFB1 (rat)"},
        "title": "PEC",
        "out_dir": "data/pec_data",
    },
}
NET_ORDER = ["full", "combatseq", "rawFDR005", "uqcombat"]
NET_LABELS = {
    "full": "Source PKN",
    "combatseq": "ComBat-seq · Fisher FDR005 PKN",
    "rawFDR005": "Raw counts · Fisher FDR005 PKN",
    "uqcombat": "UQ+ComBat · Pearson FDR005 PKN",
}


def load_outcomes(sweep_name: str) -> dict:
    """{combo_tuple: outcome_code} for a sweep (one cutoff, so one cell/combo)."""
    out = {}
    for rf in glob.glob(str(SWEEP_BASE / sweep_name / "results" / "*.json")):
        r = json.load(open(rf))
        combo = tuple(sorted(r.get("params", {}).get("exp_names") or []))
        code = OUTCOME_CODE.get(r.get("outcome"), NOT_RUN)
        if code == ERROR:
            err = (r.get("error") or "").lower()
            if any(sig in err for sig in _OVERFLOW_SIGNATURES):
                code = OVERFLOW
        out[combo] = code
    return out


def draw_heatmap(mat, row_labels, col_labels, group_sizes, title, subtitle, out_path):
    n_rows = len(row_labels)
    fig_h = max(2.4, 0.42 * n_rows + 1.8)
    fig, ax = plt.subplots(figsize=(5.2, fig_h))
    ax.imshow(mat, aspect="auto", cmap=CMAP, vmin=0, vmax=4, interpolation="nearest")

    ax.set_xticks(np.arange(-0.5, mat.shape[1], 1), minor=True)
    ax.set_yticks(np.arange(-0.5, n_rows, 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.5)
    ax.tick_params(which="minor", length=0)

    if group_sizes is not None:
        for i in range(1, n_rows):
            if group_sizes[i] != group_sizes[i - 1]:
                ax.axhline(i - 0.5, color="black", linewidth=2.2)

    ax.set_xticks(range(len(col_labels)))
    ax.set_xticklabels(col_labels, fontsize=9)
    ax.set_yticks(range(n_rows))
    ax.set_yticklabels(row_labels, fontsize=8, family="monospace")
    ax.set_title(f"{title}\n{subtitle}", fontsize=11, fontweight="bold")

    fig.legend(handles=LEGEND, loc="lower center", ncol=5, frameon=False,
               bbox_to_anchor=(0.5, -0.04), fontsize=8)
    fig.tight_layout(rect=(0.0, 0.04, 1, 1))
    out = REPO / out_path
    fig.savefig(out, dpi=300, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)
    print(f"wrote {out}")


def fig1_percombo(cell_key):
    c = CELLS[cell_key]
    sw = {
        "bgcell": load_outcomes(f"{cell_key}_methodcmp_bgcell_rawFDR005_signfix"),
        "nan": load_outcomes(f"{cell_key}_methodcmp_nan_rawFDR005_signfix"),
    }
    prio = {e: k for k, e in enumerate(c["exp_order"])}
    combos = sorted(set(sw["bgcell"]) | set(sw["nan"]),
                    key=lambda t: (-len(t), tuple(prio.get(e, 99) for e in t)))
    if not combos:  # nothing run yet — show the full lattice as not-run
        from itertools import combinations
        exps = c["exp_order"]
        combos = sorted(
            (tuple(sorted(x)) for k in range(1, len(exps) + 1)
             for x in combinations(exps, k)),
            key=lambda t: (-len(t), tuple(prio.get(e, 99) for e in t)))
    mat = np.full((len(combos), 2), NOT_RUN, int)
    for i, combo in enumerate(combos):
        mat[i, 0] = sw["bgcell"].get(combo, NOT_RUN)
        mat[i, 1] = sw["nan"].get(combo, NOT_RUN)
    row_labels = [" + ".join(c["labels"][e] for e in combo) for combo in combos]
    sizes = [len(combo) for combo in combos]
    draw_heatmap(mat, row_labels, METHOD_COLS, sizes,
                 f"{c['title']} — per-combo solvability",
                 "Raw counts · Fisher FDR005 PKN · padj<0.05, |lfc|>=1.5",
                 f"{c['out_dir']}/solvability_methodcmp_percombo_{cell_key}.png")


def fig2_networks(cell_key):
    c = CELLS[cell_key]
    full = tuple(sorted(c["exp_order"]))
    mat = np.full((len(NET_ORDER), 2), NOT_RUN, int)
    for i, net in enumerate(NET_ORDER):
        for j, method in enumerate(("bgcell", "nan")):
            sw = load_outcomes(f"{cell_key}_methodcmp_{method}_{net}_signfix")
            # raw-FDR005 full combo lives in the per-combo Fig-1 sweep
            if net == "rawFDR005" and not sw:
                sw = load_outcomes(f"{cell_key}_methodcmp_{method}_rawFDR005_signfix")
            mat[i, j] = sw.get(full, NOT_RUN)
    row_labels = [NET_LABELS[n] for n in NET_ORDER]
    draw_heatmap(mat, row_labels, METHOD_COLS, None,
                 f"{c['title']} — full-combo solvability across networks",
                 "All experiments · padj<0.05, |lfc|>=1.5",
                 f"{c['out_dir']}/solvability_methodcmp_networks_{cell_key}.png")


if __name__ == "__main__":
    for cell_key in CELLS:
        fig1_percombo(cell_key)
        fig2_networks(cell_key)
