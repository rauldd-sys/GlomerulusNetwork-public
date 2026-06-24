"""Render a (bin_threshold x experiment_combo) outcome heatmap from runs_sweep/."""

import json
import glob
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

RUNS_DIR = Path(__file__).parent / "runs_filtered_corr_0077"
OUT_DIR = Path(__file__).parent / "plots"
OUT_DIR.mkdir(exist_ok=True)

EXPERIMENTS = ["GPR124_OE", "LATS2_OE", "RARRES1_OE", "VASN_KD"]
SHORT = {
    "GPR124_OE": "GPR",
    "LATS2_OE": "LAT",
    "RARRES1_OE": "ROE",
    "VASN_KD": "VKD",
}
ALL_BINS = [0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5]

# Outcome encoding
SUCCESS, NO_SOL, ERROR, MISSING = 1, -1, -2, 0
COLORS = {SUCCESS: "#2ca02c", NO_SOL: "#d62728", ERROR: "#7f7f7f", MISSING: "#f0f0f0"}

# 1) Load
records = []
for f in glob.glob(str(RUNS_DIR / "*.json")):
    d = json.load(open(f))
    p = d["params"]
    if p.get("maxclause") != 3:
        continue
    inc = tuple(sorted(p.get("include_exps") or []))
    deseq = tuple(sorted(p.get("deseq_exps") or []))
    nordic = tuple(e for e in inc if e not in deseq)
    o = d["outcome"]
    code = {"SUCCESS": SUCCESS, "DEGENERATE": SUCCESS, "NO_SOLUTION": NO_SOL, "ERROR": ERROR}.get(o, MISSING)
    records.append(
        {
            "bin": p["bin_threshold"],
            "size": len(inc),
            "mode": "allNORDic" if not deseq else f"{len(deseq)}DESeq2",
            "nordic": nordic,
            "deseq": deseq,
            "include": inc,
            "outcome_code": code,
            "wall_min": (d.get("wall_time_seconds") or 0) / 60,
        }
    )


# 2) Build row order: by (size, mode, nordic, deseq)
def short_combo(inc, nordic, deseq):
    inc = list(inc)
    nordic = list(nordic)
    deseq = list(deseq)
    if not deseq:
        return "+".join(SHORT[e] for e in nordic) + " [N]"
    n_part = "+".join(SHORT[e] for e in nordic) if nordic else "—"
    d_part = "+".join(SHORT[e] for e in deseq)
    return f"{n_part} | D:{d_part}"


unique_combos = {}  # (size, mode, nordic, deseq) -> label
for r in records:
    key = (r["size"], r["mode"], r["nordic"], r["deseq"])
    unique_combos.setdefault(key, short_combo(r["include"], r["nordic"], r["deseq"]))

rows = sorted(unique_combos.keys(), key=lambda k: (k[0], k[1], k[2], k[3]))
row_idx = {row: i for i, row in enumerate(rows)}
labels = [unique_combos[r] for r in rows]

# 3) Build matrix
n_rows, n_cols = len(rows), len(ALL_BINS)
M = np.full((n_rows, n_cols), MISSING, dtype=int)
W = np.full((n_rows, n_cols), np.nan)
for r in records:
    key = (r["size"], r["mode"], r["nordic"], r["deseq"])
    i = row_idx[key]
    j = ALL_BINS.index(r["bin"])
    if r["outcome_code"] != MISSING:
        M[i, j] = r["outcome_code"]
        W[i, j] = r["wall_min"]

# 4) Plot
fig_h = max(8, n_rows * 0.22)
fig, ax = plt.subplots(figsize=(11, fig_h))

cmap_data = np.zeros((n_rows, n_cols, 3))
for i in range(n_rows):
    for j in range(n_cols):
        c = COLORS[M[i, j]]
        cmap_data[i, j] = [
            int(c[1:3], 16) / 255,
            int(c[3:5], 16) / 255,
            int(c[5:7], 16) / 255,
        ]

ax.imshow(cmap_data, aspect="auto", interpolation="nearest")

# Group separators between combo sizes
prev_size = rows[0][0]
prev_mode = rows[0][1]
for i, row in enumerate(rows):
    if row[0] != prev_size or row[1] != prev_mode:
        ax.axhline(i - 0.5, color="black", linewidth=0.8)
    prev_size, prev_mode = row[0], row[1]

ax.set_xticks(range(n_cols))
ax.set_xticklabels([f"{b:g}" for b in ALL_BINS])
ax.set_xlabel("bin_threshold")
ax.set_yticks(range(n_rows))
ax.set_yticklabels(labels, fontsize=7)
ax.set_ylabel("Experiment composition  (N=allNORDic, D:=DESeq2)")
ax.set_title(
    "Run outcomes — STRING=0.5, maxclause=3\n"
    f"{len(records)} runs across {n_rows} unique compositions × {n_cols} bin thresholds"
)

# Annotate wall time on cells with a result
for i in range(n_rows):
    for j in range(n_cols):
        if M[i, j] != MISSING and not np.isnan(W[i, j]):
            ax.text(
                j,
                i,
                f"{W[i, j]:.0f}",
                ha="center",
                va="center",
                fontsize=5,
                color="white" if M[i, j] != MISSING else "black",
            )

# Legend
legend_handles = [
    mpatches.Patch(color=COLORS[SUCCESS], label="SUCCESS"),
    mpatches.Patch(color=COLORS[NO_SOL], label="NO_SOLUTION"),
    mpatches.Patch(color=COLORS[ERROR], label="ERROR"),
    mpatches.Patch(color=COLORS[MISSING], label="not run"),
]
ax.legend(
    handles=legend_handles, loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=8
)

plt.tight_layout()
out_path = OUT_DIR / "sweep_outcome_filtered_corr_0077_grid.png"
plt.savefig(out_path, dpi=170, bbox_inches="tight")
print(f"Saved: {out_path}")

# 5) Also a summary tally
print()
print(f"{'group':<32} {'cells':<6} {'SUCC':<5} {'NO_SOL':<7} {'ERR':<4} {'miss':<5}")
print("-" * 70)
groups = {}
for r in records:
    g = (r["size"], r["mode"])
    groups.setdefault(g, []).append(r["outcome_code"])
for g, codes in sorted(groups.items()):
    s = codes.count(SUCCESS)
    ns = codes.count(NO_SOL)
    e = codes.count(ERROR)
    print(f"{f'{g[0]}-exp {g[1]}':<32} {len(codes):<6} {s:<5} {ns:<7} {e:<4} —")
