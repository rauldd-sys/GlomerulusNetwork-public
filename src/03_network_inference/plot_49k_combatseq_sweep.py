"""
Heatmap of 49k-gene ComBat-seq sweep outcomes.

Two panels side-by-side (STRING 0.5 vs 0.6):
  Rows   — experiment combinations (1-exp → 4-exp)
  Cols   — bin_threshold values
  Colour — outcome (SOLVED / NO_SOLUTION / TIMEOUT)
  Text   — wall-clock minutes
"""

import os
import re
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

# ── config ──────────────────────────────────────────────────────────
SWEEP_DIR = "/import/pr_mending/Raul/Sweep_49k_CombatSeq/trial_limit1"
OUT_DIR = Path(__file__).parent / "plots"
OUT_DIR.mkdir(exist_ok=True)

# outcome codes
SUCCESS, NO_SOL, TIMEOUT, NOT_RUN = 1, -1, -3, 0
COLORS = {
    SUCCESS: "#2ca02c",   # green
    NO_SOL:  "#d62728",   # red
    TIMEOUT: "#ff7f0e",   # orange
    NOT_RUN: "#f0f0f0",   # light gray
}
LABELS = {
    SUCCESS: "SOLVED",
    NO_SOL:  "NO_SOLUTION",
    TIMEOUT: "TIMEOUT",
    NOT_RUN: "not run",
}

SHORT = {
    "GPR124_OE":  "GPR",
    "LATS2_OE":   "LAT",
    "RARRES1_OE": "RAR",
    "VASN_KD":    "VKD",
}

# directory name pattern
DIR_RE = re.compile(
    r"^(?P<exps>.+)_STRING(?P<string>[0-9.]+)_bin(?P<bin>[0-9.]+)_maxcl(?P<mc>\d+)_seed\d+$"
)


def parse_dir(name):
    """Parse directory name → (exp_tuple, string_score, bin_threshold)."""
    m = DIR_RE.match(name)
    if not m:
        return None
    exps = tuple(sorted(m.group("exps").split("+")))
    return exps, float(m.group("string")), float(m.group("bin"))


def classify(run_dir):
    """Classify outcome and extract wall-time (minutes) from out.log."""
    bnet = os.path.join(run_dir, "solution.bnet")
    sol_files = [f for f in os.listdir(run_dir)
                 if f.startswith("SOLUTIONS-") and f.endswith(".asp")]
    log = os.path.join(run_dir, "out.log")

    # Check for solved: solution.bnet OR inferred solution files
    if os.path.exists(bnet) or any(
        f.startswith("inferred_") and f.endswith(".png")
        for f in os.listdir(run_dir)
    ):
        code = SUCCESS
    elif os.path.exists(log):
        text = open(log).read()
        if "No solution found" in text:
            code = NO_SOL
        elif "100%" in text:
            # Finished but unclear outcome
            code = NO_SOL
        else:
            code = TIMEOUT
    else:
        code = NOT_RUN

    # Extract wall time from tqdm line: [HH:MM:SS<..., NNN.NNs/it]
    wall_min = float("nan")
    if os.path.exists(log):
        text = open(log).read()
        # Match "1/1 [H:MM:SS<" or just seconds from "NNN.NNs/it]"
        m = re.search(r"1/1 \[(\d+):(\d+):(\d+)<", text)
        if m:
            h, mi, s = int(m.group(1)), int(m.group(2)), int(m.group(3))
            wall_min = h * 60 + mi + s / 60
        else:
            m = re.search(r"1/1 \[(\d+):(\d+)<", text)
            if m:
                mi, s = int(m.group(1)), int(m.group(2))
                wall_min = mi + s / 60

    return code, wall_min


# ── scan all directories ────────────────────────────────────────────
records = []
for name in os.listdir(SWEEP_DIR):
    full = os.path.join(SWEEP_DIR, name)
    if not os.path.isdir(full):
        continue
    parsed = parse_dir(name)
    if not parsed:
        continue
    exps, string_score, bin_thresh = parsed
    code, wall_min = classify(full)
    label = "+".join(SHORT[e] for e in exps)
    records.append({
        "exps": exps,
        "label": label,
        "n_exps": len(exps),
        "string": string_score,
        "bin": bin_thresh,
        "code": code,
        "wall_min": wall_min,
    })

# ── axes ────────────────────────────────────────────────────────────
STRING_SCORES = sorted(set(r["string"] for r in records))
ALL_BINS = sorted(set(r["bin"] for r in records))

# Unique exp combos sorted by (n_exps, label)
combos = sorted(set((r["n_exps"], r["exps"], r["label"]) for r in records))
row_labels = [c[2] for c in combos]
combo_idx = {c[1]: i for i, c in enumerate(combos)}
n_rows = len(combos)
n_cols = len(ALL_BINS)

# Group separators between different n_exps
sep_rows = []
prev_n = combos[0][0]
for ci, c in enumerate(combos):
    if c[0] != prev_n:
        sep_rows.append(ci)
    prev_n = c[0]


def build_matrix(records, string_val):
    """Build outcome + wall-time matrices for a given STRING score."""
    M = np.full((n_rows, n_cols), NOT_RUN, dtype=int)
    W = np.full((n_rows, n_cols), np.nan)
    for r in records:
        if r["string"] != string_val:
            continue
        i = combo_idx[r["exps"]]
        j = ALL_BINS.index(r["bin"])
        M[i, j] = r["code"]
        W[i, j] = r["wall_min"]
    return M, W


# ── plot ────────────────────────────────────────────────────────────
fig, axes = plt.subplots(1, len(STRING_SCORES),
                         figsize=(7 * len(STRING_SCORES),
                                  max(8, n_rows * 0.48)),
                         gridspec_kw={"wspace": 0.35})
if len(STRING_SCORES) == 1:
    axes = [axes]


def render_panel(ax, M, W, title):
    nr, nc = M.shape
    img = np.zeros((nr, nc, 3))
    for i in range(nr):
        for j in range(nc):
            c = COLORS[M[i, j]]
            img[i, j] = [int(c[1:3], 16) / 255,
                         int(c[3:5], 16) / 255,
                         int(c[5:7], 16) / 255]

    ax.imshow(img, aspect="auto", interpolation="nearest")

    for s in sep_rows:
        ax.axhline(s - 0.5, color="black", linewidth=1.0)

    # Wall-time annotations
    for i in range(nr):
        for j in range(nc):
            if M[i, j] != NOT_RUN and not np.isnan(W[i, j]):
                txt = f"{W[i, j]:.0f}" if W[i, j] < 100 else f"{W[i, j]:.0f}"
                ax.text(j, i, txt, ha="center", va="center",
                        fontsize=5.5, color="white",
                        fontweight="bold" if M[i, j] == SUCCESS else "normal")

    ax.set_xticks(range(nc))
    ax.set_xticklabels([f"{b:g}" for b in ALL_BINS], fontsize=9)
    ax.set_xlabel("bin_threshold", fontsize=10)
    ax.set_yticks(range(nr))
    ax.set_yticklabels(row_labels, fontsize=8)
    ax.set_title(title, fontsize=11, fontweight="bold")


for ax, sv in zip(axes, STRING_SCORES):
    M, W = build_matrix(records, sv)
    render_panel(ax, M, W, f"STRING score = {sv}")

# Shared legend
legend_handles = [mpatches.Patch(color=COLORS[k], label=LABELS[k])
                  for k in [SUCCESS, NO_SOL, TIMEOUT, NOT_RUN]]
fig.legend(handles=legend_handles, loc="lower center", ncol=4, fontsize=9,
           bbox_to_anchor=(0.5, -0.02))

n_total = len(records)
n_solved = sum(1 for r in records if r["code"] == SUCCESS)
fig.suptitle(
    f"NORDic inference — 49k-gene ComBat-seq + FDR005 PKN\n"
    f"per-experiment binarization  |  maxclause=3  |  "
    f"{n_solved}/{n_total} solved  |  numbers = minutes",
    fontsize=12, y=1.02,
)

plt.tight_layout()
out_path = OUT_DIR / "49k_combatseq_sweep_grid.png"
plt.savefig(out_path, dpi=170, bbox_inches="tight")
print(f"Saved: {out_path}")

# ── summary table ───────────────────────────────────────────────────
print()
for sv in STRING_SCORES:
    sub = [r for r in records if r["string"] == sv]
    total = len(sub)
    solved = sum(1 for r in sub if r["code"] == SUCCESS)
    nosol = sum(1 for r in sub if r["code"] == NO_SOL)
    tmout = sum(1 for r in sub if r["code"] == TIMEOUT)
    print(f"STRING {sv}  total={total:3d}  SOLVED={solved:3d}  "
          f"NO_SOL={nosol:3d}  TIMEOUT={tmout:3d}")
