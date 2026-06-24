"""
Publication-quality solvability heatmaps — one figure per parameter sweep.

For every NORDic inference sweep, the grid of runs (experiment combination ×
binarization cutoff, optionally faceted by STRING score) is rendered as a
categorical heatmap of the solver outcome:

    SOLVED (SAT)  ·  NO SOLUTION (UNSAT)  ·  ERROR  ·  no result

Outcomes come from the per-run result JSONs (the authoritative, post-recovery
record). The full intended grid comes from the param JSONs, so cells that never
produced a result are shown explicitly as "no result" rather than silently
dropped. Where several runs share the same cell (relaunches / recovered jobs)
the most informative outcome is kept (SOLVED > NO SOLUTION > ERROR).

Outputs (300-dpi PNG + vector PDF) -> plots/sweep_heatmaps/.
"""

from __future__ import annotations

import glob
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.lines import Line2D
import numpy as np

# ── paths ────────────────────────────────────────────────────────────
SWEEP_BASE = "/users/biocomp/duran/src/condor_sweep/sweep_jobs"
OUT_DIR = Path(__file__).parent / "plots" / "sweep_heatmaps"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# ── outcome encoding ─────────────────────────────────────────────────
# integer codes used inside the matrix
NO_RESULT, SOLVED, NO_SOL, ERROR = 0, 1, 2, 3
CODE_FROM_OUTCOME = {
    "SUCCESS": SOLVED,
    "DEGENERATE": SOLVED,
    "NO_SOLUTION": NO_SOL,
    "ERROR": ERROR,
    "TIMEOUT": ERROR,
}
# preference when several runs land on the same cell (higher = wins)
PREFERENCE = {NO_RESULT: 0, ERROR: 1, NO_SOL: 2, SOLVED: 3}

# colour-blind-safe categorical palette (ColorBrewer Dark2 + neutral)
COLORS = {
    NO_RESULT: "#f4f4f4",   # near-white
    SOLVED:    "#1b9e77",   # teal-green
    NO_SOL:    "#d95f02",   # orange
    ERROR:     "#7570b3",   # muted purple
}
LABELS = {
    SOLVED:    "Solved (SAT)",
    NO_SOL:    "No solution (UNSAT)",
    ERROR:     "Error",
    NO_RESULT: "No result",
}

# ── short experiment codes (all cell types) ──────────────────────────
SHORT = {
    # podocyte
    "GPR124_OE": "GPR124", "LATS2_OE": "LATS2",
    "RARRES1_OE": "RARRES1", "VASN_KD": "VASN",
    # PEC
    "PEC_EGFR_OE": "EGFR", "PEC_TGFB1_OE": "TGFB1",
    # glomerulus (strategy B)
    "HumanGlom_FSGS": "hGLOM", "MouseGlom_VASN_KO": "mVASN",
    "GSE104066_NEPTUNE_FSGS": "NEPTUNE",
    "GSE104948_GPL22945_FSGS": "GPL22945",
    "GSE104948_GPL24120_FSGS": "GPL24120",
}


def short(e: str) -> str:
    return SHORT.get(e, e[:8])


# ── sweep catalogue ──────────────────────────────────────────────────
# dirs: first entry supplies the param grid; all entries supply results.
def S(name, dirs, title, sub, xkind):
    return dict(name=name, dirs=dirs, title=title, sub=sub, xkind=xkind)


ZETA = "Binarization threshold  ζ"
PADJ = "DESeq2 adjusted-p cutoff"

SWEEPS = [
    # ── threshold binarization (per-experiment) ──────────────────────
    S("pod_combatseq_threshold", ["combatseq_perexp_allzero_limit100"],
      "Podocyte — ComBat-seq counts, threshold binarization",
      "FDR005 per-exp PKN · maxclause 3 · BoNesis limit 100", ZETA),
    S("pod_rawcounts_threshold", ["rawcounts_perexp_allzero_limit100"],
      "Podocyte — raw counts, threshold binarization",
      "FDR005 per-exp PKN · maxclause 3 · BoNesis limit 100", ZETA),
    S("pod_rawcounts_FDR010_threshold", ["rawcounts_perexp_FDR010_limit100"],
      "Podocyte — raw counts, threshold binarization",
      "FDR010 per-exp PKN (looser) · maxclause 3 · BoNesis limit 100", ZETA),
    S("pec_rawcounts_threshold", ["pec_raw_perexp_allzero_limit100"],
      "PEC — raw counts, threshold binarization",
      "FDR005 per-exp PKN · maxclause 3 · BoNesis limit 100", ZETA),
    S("pec_rawcounts_FDR010_threshold", ["pec_raw_perexp_FDR010_limit100"],
      "PEC — raw counts, threshold binarization",
      "FDR010 per-exp PKN (looser) · maxclause 3 · BoNesis limit 100", ZETA),
    S("glom_stratB_FDR001_threshold",
      ["glom_stratB_disease_FDR001_limit100", "stratB_disease_FDR001_limit100"],
      "Glomerulus (Strategy B) — threshold binarization",
      "FDR001 per-exp PKN · maxclause 3 · BoNesis limit 100", ZETA),
    S("glom_stratB_FDR005_threshold",
      ["glom_stratB_disease_node_limit100", "stratB_disease_node_limit100"],
      "Glomerulus (Strategy B) — threshold binarization",
      "FDR005 per-exp PKN · maxclause 3 · BoNesis limit 100", ZETA),
    # ── Strategy A: single-experiment (MouseGlom_VASN_KO) probes ──────
    S("glom_stratA_vasn_FDR001_threshold", ["glom_stratA_vasn_FDR001_limit100"],
      "Glomerulus (Strategy A) — VASN-only, threshold binarization",
      "FDR001 per-exp PKN · maxclause 3 · BoNesis limit 100 (partial sweep)",
      ZETA),
    S("glom_stratA_vasn_FDR005_threshold", ["glom_stratA_vasn_only_limit100"],
      "Glomerulus (Strategy A) — VASN-only, threshold binarization",
      "FDR005 per-exp PKN · maxclause 3 · BoNesis limit 100 (partial sweep)",
      ZETA),
    # ── DESeq2 binarization ──────────────────────────────────────────
    S("glom_deseq2_nan", ["glom_deseq2_nan_stratB_limit100"],
      "Glomerulus (Strategy B) — DESeq2 binarization (init = NaN)",
      "FDR005 per-exp PKN · |log2FC| ≥ 1.5 · maxclause 3", PADJ),
    S("glom_deseq2_rlog", ["glom_deseq2_rlog_stratB_limit100"],
      "Glomerulus (Strategy B) — DESeq2 binarization (init = rlog)",
      "FDR005 per-exp PKN · |log2FC| ≥ 1.5 · maxclause 3", PADJ),
    S("glom_deseq2_framework", ["glom_deseq2_framework_stratB_limit100"],
      "Glomerulus (Strategy B) — DESeq2 binarization (init = framework)",
      "FDR005 per-exp PKN · |log2FC| ≥ 1.5 · maxclause 3", PADJ),
    S("pod_deseq2_nan", ["pod_deseq2_nan_limit100"],
      "Podocyte — DESeq2 binarization (init = NaN)",
      "FDR005 per-exp PKN · |log2FC| ≥ 1.5 · maxclause 3", PADJ),
    S("pod_deseq2_rlog", ["pod_deseq2_rlog_limit100"],
      "Podocyte — DESeq2 binarization (init = rlog)",
      "FDR005 per-exp PKN · |log2FC| ≥ 1.5 · maxclause 3", PADJ),
    S("pod_deseq2_framework", ["pod_deseq2_framework_limit100"],
      "Podocyte — DESeq2 binarization (init = framework)",
      "FDR005 per-exp PKN · |log2FC| ≥ 1.5 · maxclause 3", PADJ),
    S("pec_deseq2_nan", ["pec_deseq2_nan_limit100"],
      "PEC — DESeq2 binarization (init = NaN)",
      "FDR005 per-exp PKN · |log2FC| ≥ 1.5 · maxclause 3", PADJ),
    S("pec_deseq2_rlog", ["pec_deseq2_rlog_limit100"],
      "PEC — DESeq2 binarization (init = rlog)",
      "FDR005 per-exp PKN · |log2FC| ≥ 1.5 · maxclause 3", PADJ),
    S("pec_deseq2_framework", ["pec_deseq2_framework_limit100"],
      "PEC — DESeq2 binarization (init = framework)",
      "FDR005 per-exp PKN · |log2FC| ≥ 1.5 · maxclause 3", PADJ),
]


# ── data loading ─────────────────────────────────────────────────────
def _safe_load(path):
    try:
        with open(path) as fh:
            return json.load(fh)
    except (json.JSONDecodeError, OSError):
        return None


def load_cells(dirs):
    """Return {(exps, bin, string): {code, wall_min}} for one logical sweep.

    Grid from param files (first dir that has them); outcomes from result
    files across *all* dirs. Best outcome wins per cell.
    """
    cells = {}

    # 1) intended grid from params
    for d in dirs:
        for pf in glob.glob(f"{SWEEP_BASE}/{d}/params/*.json"):
            p = _safe_load(pf)
            if not p:
                continue
            key = (tuple(sorted(p["exp_names"])),
                   p.get("bin_threshold"), p.get("string_score"))
            cells.setdefault(key, NO_RESULT)

    # 2) outcomes from results (best wins)
    for d in dirs:
        for rf in glob.glob(f"{SWEEP_BASE}/{d}/results/*.json"):
            r = _safe_load(rf)
            if not r:
                continue
            p = r.get("params", {})
            if "exp_names" not in p:
                continue
            key = (tuple(sorted(p["exp_names"])),
                   p.get("bin_threshold"), p.get("string_score"))
            code = CODE_FROM_OUTCOME.get(r.get("outcome"), NO_RESULT)
            if PREFERENCE[code] >= PREFERENCE[cells.get(key, NO_RESULT)]:
                cells[key] = code
    return cells


def build_matrices(cells):
    """cells -> per-STRING (string_score, matrix), bins, row_labels, ..."""
    strings = sorted({k[2] for k in cells if k[2] is not None})
    if not strings:
        strings = [None]
    bins = sorted({k[1] for k in cells if k[1] is not None})

    combos = sorted({k[0] for k in cells}, key=lambda e: (len(e), e))
    row_labels = ["+".join(short(x) for x in c) for c in combos]
    combo_idx = {c: i for i, c in enumerate(combos)}

    sep_rows, prev = [], None
    for i, c in enumerate(combos):
        if prev is not None and len(c) != prev:
            sep_rows.append(i)
        prev = len(c)

    panels = []
    for sv in strings:
        M = np.full((len(combos), len(bins)), NO_RESULT, dtype=int)
        for (exps, b, s), code in cells.items():
            if s != sv or b is None:
                continue
            M[combo_idx[exps], bins.index(b)] = code
        panels.append((sv, M))
    return panels, bins, row_labels, sep_rows, combos


# ── rendering ────────────────────────────────────────────────────────
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "pdf.fonttype": 42, "ps.fonttype": 42,   # editable text in vector output
    "svg.fonttype": "none",
    "axes.linewidth": 0.6,
})

CMAP = ListedColormap([COLORS[NO_RESULT], COLORS[SOLVED],
                       COLORS[NO_SOL], COLORS[ERROR]])
NORM = BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5], CMAP.N)


def render_sweep(sweep):
    cells = load_cells(sweep["dirs"])
    if not cells:
        print(f"[skip] {sweep['name']}: no data")
        return None
    panels, bins, row_labels, sep_rows, combos = build_matrices(cells)
    n_rows, n_cols, n_pan = len(row_labels), len(bins), len(panels)

    # ── geometry, all in inches → fully predictable figures ──────────
    CELL = 0.40                                   # square cells
    max_chars = max(len(s) for s in row_labels)
    M_LEFT = 0.42 + 0.066 * max_chars             # room for y labels
    M_RIGHT = 0.78                                # room for "k-exp" tags
    M_TOP = 1.06                                  # title + subtitle (+ STRING)
    M_BOT = 1.02                                  # x label + legend
    GAP = 0.55                                    # gap between STRING panels
    axis_w = n_cols * CELL
    panels_w = n_pan * axis_w + (n_pan - 1) * GAP
    fig_w = M_LEFT + panels_w + M_RIGHT
    fig_h = M_TOP + n_rows * CELL + M_BOT

    fig, axes = plt.subplots(
        1, n_pan, figsize=(fig_w, fig_h), squeeze=False,
        gridspec_kw={"wspace": GAP / axis_w})
    axes = axes[0]
    fig.subplots_adjust(left=M_LEFT / fig_w, right=1 - M_RIGHT / fig_w,
                        top=1 - M_TOP / fig_h, bottom=M_BOT / fig_h)

    present = set()
    for ax, (sv, M) in zip(axes, panels):
        present.update(np.unique(M).tolist())
        ax.imshow(M, cmap=CMAP, norm=NORM, aspect="auto",
                  interpolation="nearest")

        # thin white grid between cells
        ax.set_xticks(np.arange(-0.5, n_cols, 1), minor=True)
        ax.set_yticks(np.arange(-0.5, n_rows, 1), minor=True)
        ax.grid(which="minor", color="white", linewidth=1.1)
        ax.tick_params(which="minor", length=0)

        # combo-size separators
        for s in sep_rows:
            ax.axhline(s - 0.5, color="black", linewidth=1.1)

        ax.set_xticks(range(n_cols))
        ax.set_xticklabels([f"{b:g}" for b in bins], fontsize=8)
        ax.set_xlabel(sweep["xkind"], fontsize=10)
        if sv is not None:
            ax.set_title(f"STRING ≥ {sv:g}", fontsize=10,
                         fontweight="bold", pad=5)
        for sp in ax.spines.values():
            sp.set_visible(False)

    # y labels on first panel only
    axes[0].set_yticks(range(n_rows))
    axes[0].set_yticklabels(row_labels, fontsize=7.6, family="monospace")
    axes[0].tick_params(axis="y", length=0)
    for ax in axes[1:]:
        ax.set_yticks([])

    # combo-size tags in the clear right margin of the last panel
    if sep_rows:
        bounds = [0] + sep_rows + [n_rows]
        for a, b in zip(bounds[:-1], bounds[1:]):
            axes[-1].text(n_cols - 0.4, (a + b - 1) / 2,
                          f"{len(combos[a])}-exp", ha="left", va="center",
                          fontsize=7.5, color="#666666", clip_on=False)

    # summary across all panels
    allM = np.concatenate([M.ravel() for _, M in panels])
    n_run = int((allM != NO_RESULT).sum())
    n_solved = int((allM == SOLVED).sum())
    pct = 100 * n_solved / n_run if n_run else 0.0

    fig.text(0.5, 1 - 0.34 / fig_h, sweep["title"],
             ha="center", va="top", fontsize=13, fontweight="bold")
    fig.text(0.5, 1 - 0.66 / fig_h,
             f"{sweep['sub']}   |   {n_solved}/{n_run} solved ({pct:.0f}%)",
             ha="center", va="top", fontsize=9, color="#333333")

    # legend (only categories present) inside the bottom margin
    order = [SOLVED, NO_SOL, ERROR, NO_RESULT]
    handles = [Line2D([0], [0], marker="s", linestyle="none", markersize=10,
                      markerfacecolor=COLORS[c], markeredgecolor="#cccccc",
                      markeredgewidth=0.5, label=LABELS[c])
               for c in order if c in present]
    fig.legend(handles=handles, loc="lower center", ncol=len(handles),
               fontsize=9, frameon=False,
               bbox_to_anchor=(0.5, 0.16 / fig_h))

    png = OUT_DIR / f"{sweep['name']}.png"
    pdf = OUT_DIR / f"{sweep['name']}.pdf"
    fig.savefig(png, dpi=300, bbox_inches="tight", pad_inches=0.12)
    fig.savefig(pdf, bbox_inches="tight", pad_inches=0.12)
    plt.close(fig)
    return dict(name=sweep["name"], n_run=n_run, n_solved=n_solved,
                pct=pct, png=str(png))


# ── run ──────────────────────────────────────────────────────────────
if __name__ == "__main__":
    print(f"Output dir: {OUT_DIR}\n")
    rows = []
    for sw in SWEEPS:
        r = render_sweep(sw)
        if r:
            rows.append(r)
            print(f"  saved {r['name']:34s}  "
                  f"{r['n_solved']:3d}/{r['n_run']:3d} solved "
                  f"({r['pct']:3.0f}%)")
    print(f"\n{len(rows)} heatmaps written to {OUT_DIR}")
