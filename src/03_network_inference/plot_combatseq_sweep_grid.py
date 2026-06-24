"""
Heatmap of ComBat-seq + FDR005-filtered PKN sweep outcomes.

Two panels side-by-side:
  Left  — pooled binarization (combatseq_FDR005_ablation, 14 exp combos × 6 bins)
  Right — per-experiment binarization (combatseq_FDR005_perexp, 15 exp combos × 6 bins)

Outcomes classified from result JSONs + log cross-check.
"""

import json
import glob
import os
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

# ── directories ──────────────────────────────────────────────────────
SWEEP_BASE = "/users/biocomp/duran/src/condor_sweep/sweep_jobs"
SWEEPS = {
    "pooled": f"{SWEEP_BASE}/combatseq_FDR005_ablation",
    "per_exp": f"{SWEEP_BASE}/combatseq_FDR005_perexp",
}
OUT_DIR = Path(__file__).parent / "plots"
OUT_DIR.mkdir(exist_ok=True)

# ── outcome codes ────────────────────────────────────────────────────
SUCCESS, NO_SOL, CRASH, TIMEOUT, NOT_RUN = 1, -1, -2, -3, 0
COLORS = {
    SUCCESS:  "#2ca02c",   # green
    NO_SOL:   "#d62728",   # red
    CRASH:    "#9467bd",   # purple
    TIMEOUT:  "#ff7f0e",   # orange
    NOT_RUN:  "#f0f0f0",   # light gray
}
LABELS = {
    SUCCESS:  "SOLVED",
    NO_SOL:   "NO_SOLUTION",
    CRASH:    "CRASH / ERROR",
    TIMEOUT:  "TIMEOUT",
    NOT_RUN:  "not run",
}

SHORT = {
    "GPR124_OE": "GPR",
    "LATS2_OE":  "LAT",
    "RARRES1_OE": "RAR",
    "VASN_KD":   "VKD",
}


def classify_from_log(sweep_dir, job_idx):
    """Classify outcome from stdout/stderr logs when no result JSON exists."""
    stdout = f"{sweep_dir}/logs/job_{job_idx}.out"
    stderr = f"{sweep_dir}/logs/job_{job_idx}.err"

    has_out = os.path.exists(stdout) and os.path.getsize(stdout) > 0
    has_err = os.path.exists(stderr) and os.path.getsize(stderr) > 0

    if not has_out and not has_err:
        return NOT_RUN

    # Check stderr for tracebacks
    if has_err:
        try:
            err_text = open(stderr).read()
            if "Traceback" in err_text or "Error" in err_text:
                return CRASH
        except:
            pass

    # Check stdout for outcome markers
    if has_out:
        try:
            out_text = open(stdout).read()
            if "No solution found" in out_text or "NO_SOLUTION" in out_text:
                return NO_SOL
            if "SUCCESS" in out_text or "solution.bnet" in out_text:
                return SUCCESS
            if "TIMEOUT" in out_text or "timed out" in out_text.lower():
                return TIMEOUT
            if "Failed" in out_text:
                return NO_SOL
            # Log exists but no clear marker — probably crashed mid-run
            if len(out_text) > 100:
                return CRASH
        except:
            pass

    return NOT_RUN


def load_sweep(sweep_dir, mode_name):
    """Load all results from a single sweep directory."""
    records = []
    param_files = sorted(glob.glob(f"{sweep_dir}/params/job_*.json"))
    result_files = glob.glob(f"{sweep_dir}/results/result_*.json")

    # Index results by (exp_tuple, bin_threshold)
    result_lookup = {}
    for rf in result_files:
        try:
            d = json.load(open(rf))
            p = d["params"]
            key = (tuple(sorted(p["exp_names"])), p["bin_threshold"])
            result_lookup[key] = d
        except:
            pass

    for i, pf in enumerate(param_files):
        pd = json.load(open(pf))
        exps = tuple(sorted(pd["exp_names"]))
        bt = pd["bin_threshold"]
        key = (exps, bt)

        if key in result_lookup:
            d = result_lookup[key]
            o = d["outcome"]
            if o in ("SUCCESS", "DEGENERATE"):
                code = SUCCESS
            elif o == "NO_SOLUTION":
                code = NO_SOL
            elif o == "ERROR":
                code = CRASH
            elif o == "TIMEOUT":
                code = TIMEOUT
            else:
                code = NOT_RUN
            wall = (d.get("wall_time_seconds") or 0) / 60
        else:
            # No result JSON — classify from logs
            code = classify_from_log(sweep_dir, i)
            wall = float("nan")

        label = "+".join(SHORT[e] for e in exps)
        records.append({
            "exps": exps,
            "label": label,
            "bin": bt,
            "mode": mode_name,
            "code": code,
            "wall_min": wall,
            "n_exps": len(exps),
        })

    return records


# ── load both sweeps ─────────────────────────────────────────────────
pooled_records = load_sweep(SWEEPS["pooled"], "pooled")
perexp_records = load_sweep(SWEEPS["per_exp"], "per_exp")

ALL_BINS = sorted(set(r["bin"] for r in pooled_records + perexp_records))


def build_matrix(records):
    """Build row labels + outcome matrix + wall-time matrix."""
    # Unique exp combos, sorted by (n_exps, label)
    combos = sorted(set((r["n_exps"], r["exps"], r["label"]) for r in records))
    row_labels = [c[2] for c in combos]
    combo_idx = {c[1]: i for i, c in enumerate(combos)}

    n_rows = len(combos)
    n_cols = len(ALL_BINS)
    M = np.full((n_rows, n_cols), NOT_RUN, dtype=int)
    W = np.full((n_rows, n_cols), np.nan)

    for r in records:
        i = combo_idx[r["exps"]]
        j = ALL_BINS.index(r["bin"])
        M[i, j] = r["code"]
        W[i, j] = r["wall_min"]

    # Group separators: between different n_exps
    sep_rows = []
    prev_n = combos[0][0]
    for ci, c in enumerate(combos):
        if c[0] != prev_n:
            sep_rows.append(ci)
        prev_n = c[0]

    return M, W, row_labels, sep_rows


M_pool, W_pool, labels_pool, seps_pool = build_matrix(pooled_records)
M_perexp, W_perexp, labels_perexp, seps_perexp = build_matrix(perexp_records)

# ── plot ─────────────────────────────────────────────────────────────
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, max(10, len(labels_perexp) * 0.45)),
                                gridspec_kw={"wspace": 0.35})


def render_panel(ax, M, W, row_labels, seps, title):
    n_rows, n_cols = M.shape
    img = np.zeros((n_rows, n_cols, 3))
    for i in range(n_rows):
        for j in range(n_cols):
            c = COLORS[M[i, j]]
            img[i, j] = [int(c[1:3], 16)/255, int(c[3:5], 16)/255, int(c[5:7], 16)/255]

    ax.imshow(img, aspect="auto", interpolation="nearest")

    for s in seps:
        ax.axhline(s - 0.5, color="black", linewidth=1.0)

    # Wall-time annotations
    for i in range(n_rows):
        for j in range(n_cols):
            if M[i, j] != NOT_RUN and not np.isnan(W[i, j]):
                ax.text(j, i, f"{W[i, j]:.0f}", ha="center", va="center",
                        fontsize=5.5, color="white")

    ax.set_xticks(range(n_cols))
    ax.set_xticklabels([f"{b:g}" for b in ALL_BINS])
    ax.set_xlabel("bin_threshold", fontsize=10)
    ax.set_yticks(range(n_rows))
    ax.set_yticklabels(row_labels, fontsize=8)
    ax.set_title(title, fontsize=11, fontweight="bold")


render_panel(ax1, M_pool, W_pool, labels_pool, seps_pool,
             "Pooled binarization\n(ComBat-seq reads, FDR005 PKN)")
render_panel(ax2, M_perexp, W_perexp, labels_perexp, seps_perexp,
             "Per-experiment binarization\n(ComBat-seq reads, FDR005 PKN)")

# Shared legend
legend_handles = [mpatches.Patch(color=COLORS[k], label=LABELS[k])
                  for k in [SUCCESS, NO_SOL, CRASH, TIMEOUT, NOT_RUN]]
fig.legend(handles=legend_handles, loc="lower center", ncol=5, fontsize=9,
           bbox_to_anchor=(0.5, -0.02))

n_total = len(pooled_records) + len(perexp_records)
fig.suptitle(
    f"NORDic inference sweep — ComBat-seq reads + FDR005-filtered PKN\n"
    f"STRING score = 0.5, maxclause = 3  |  {n_total} total runs  |  numbers = run duration (min)",
    fontsize=12, y=1.02
)

plt.tight_layout()
out_path = OUT_DIR / "combatseq_FDR005_sweep_grid.png"
plt.savefig(out_path, dpi=170, bbox_inches="tight")
print(f"Saved: {out_path}")

# ── summary ──────────────────────────────────────────────────────────
print()
for name, recs in [("Pooled", pooled_records), ("Per-exp", perexp_records)]:
    total = len(recs)
    solved = sum(1 for r in recs if r["code"] == SUCCESS)
    nosol  = sum(1 for r in recs if r["code"] == NO_SOL)
    crash  = sum(1 for r in recs if r["code"] == CRASH)
    tmout  = sum(1 for r in recs if r["code"] == TIMEOUT)
    norun  = sum(1 for r in recs if r["code"] == NOT_RUN)
    print(f"{name:10s}  total={total:3d}  SOLVED={solved:3d}  NO_SOL={nosol:3d}  "
          f"CRASH={crash:3d}  TIMEOUT={tmout:3d}  NOT_RUN={norun:3d}")
