"""
Heatmap of NORDic fix verification runs.

Rows:    experiment combinations (1-exp, 2-exp, 3-exp, 4-exp)
Columns: three conditions — Baseline (pooled), In-degree Rescue (pooled), DESeq2 (rescue)

Outcomes classified from HTCondor logs (stdout + stderr), not just result JSONs:
  - SUCCESS:      solution.bnet exists AND log says SUCCESS
  - NO_SOLUTION:  solver ran to completion, no satisfying assignment
  - TIMEOUT:      wall-time / grounding exceeded limit
  - CRASH:        Python traceback in stderr
  - NOT_RUN:      no log / experiment not in this condition's sweep
"""

import os
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

# ── Paths ──────────────────────────────────────────────────────────────────
VERIFY_BASE = Path("/projects/mending/Raul/VERIFY_NORDIC_FIX")
LOG_BASE = Path("/users/biocomp/duran/src/condor_sweep/sweep_jobs")
OUT_DIR = Path(__file__).parent / "plots"
OUT_DIR.mkdir(exist_ok=True)

# ── Three conditions ───────────────────────────────────────────────────────
CONDITIONS = [
    {
        "name": "Baseline\n(pooled, no rescue)",
        "output_dir": VERIFY_BASE / "source_pkn_combatseq",
        "log_dir": LOG_BASE / "verify_fix_source_pkn" / "logs",
    },
    {
        "name": "In-degree Rescue\n(pooled + rescue)",
        "output_dir": VERIFY_BASE / "indegree_rescue",
        "log_dir": LOG_BASE / "verify_indegree_rescue" / "logs",
    },
    {
        "name": "DESeq2 + Rescue\n(no RARRES1)",
        "output_dir": VERIFY_BASE / "deseq2_no_rarres1",
        "log_dir": LOG_BASE / "deseq2_no_rarres1" / "logs",
    },
]

SHORT = {
    "GPR124_OE": "GPR124",
    "LATS2_OE": "LATS2",
    "RARRES1_OE": "RARRES1",
    "VASN_KD": "VASN",
}

# ── Outcome encoding ──────────────────────────────────────────────────────
SUCCESS, NO_SOL, TIMEOUT, CRASH, NOT_RUN = 1, -1, -2, -3, 0
COLORS = {
    SUCCESS: "#2ca02c",
    NO_SOL:  "#d62728",
    TIMEOUT: "#ff7f0e",
    CRASH:   "#7f7f7f",
    NOT_RUN: "#f0f0f0",
}
LABELS = {
    SUCCESS: "SOLVED",
    NO_SOL:  "NO_SOLUTION",
    TIMEOUT: "TIMEOUT",
    CRASH:   "CRASH / ERROR",
    NOT_RUN: "not run",
}


def _wall_from_timestamps(log_text):
    """Compute wall minutes from first and last [HH:MM:SS] timestamps in a log."""
    stamps = re.findall(r'^\[(\d{2}:\d{2}:\d{2})\]', log_text, re.MULTILINE)
    if len(stamps) >= 2:
        def to_sec(s):
            h, m, s = s.split(":")
            return int(h)*3600 + int(m)*60 + int(s)
        delta = to_sec(stamps[-1]) - to_sec(stamps[0])
        if delta < 0:
            delta += 86400  # crossed midnight
        return delta / 60.0
    return None


def _load_result_jsons(results_dir):
    """Index result JSONs by output dir name → wall_time_seconds."""
    lookup = {}
    if not results_dir.exists():
        return lookup
    for rf in results_dir.glob("result_*.json"):
        try:
            import json
            d = json.load(open(rf))
            # Build the output dir name from params to match
            p = d["params"]
            exps = "+".join(sorted(p["exp_names"]))
            wall = d.get("wall_time_seconds")
            if wall is not None:
                lookup[exps] = wall / 60.0
        except Exception:
            pass
    return lookup


def classify_from_logs(log_dir, output_dir):
    """
    Scan all job_*.out / job_*.err logs AND output directories.
    Returns {dir_name: (outcome_code, wall_minutes)}.
    """
    results = {}

    # 0) Load result JSONs for wall times
    result_json_wall = _load_result_jsons(log_dir.parent / "results")

    # 1) Classify from output directories (solution.bnet presence)
    if output_dir.exists():
        for d in sorted(output_dir.iterdir()):
            if not d.is_dir():
                continue
            name = d.name
            has_bnet = (d / "solution.bnet").exists()
            results[name] = (SUCCESS if has_bnet else NO_SOL, None)

    # 2) Refine from logs (more detail: wall time, crash detection, timeout)
    all_log_files = []
    if log_dir.exists():
        all_log_files = sorted(log_dir.glob("job_*.out")) + sorted(log_dir.glob("*retry*.out"))

    for log_file in all_log_files:
        err_file = log_file.with_suffix(".err")
        try:
            log_text = log_file.read_text(errors="replace")
        except Exception:
            continue

        # Extract output dir name from log
        m = re.search(r'VERIFY_NORDIC_FIX/[^/]+/([^\s/]+)', log_text)
        if not m:
            continue
        name = m.group(1)

        # Check stderr for crashes
        has_crash = False
        if err_file.exists():
            try:
                err_text = err_file.read_text(errors="replace")
                has_crash = bool(re.search(r'Traceback|ModuleNotFoundError|Error:', err_text))
            except Exception:
                pass

        # Classify outcome
        if has_crash:
            outcome = CRASH
        elif "TIMEOUT" in log_text or "GROUNDING_TIMEOUT" in log_text:
            outcome = TIMEOUT
        elif "MEMORY_EXCEEDED" in log_text or "CLASP_OVERFLOW" in log_text:
            outcome = CRASH
        elif "SUCCESS" in log_text:
            outcome = SUCCESS
        elif "NO_SOLUTION" in log_text:
            outcome = NO_SOL
        else:
            outcome = NOT_RUN

        # Wall time: try "after X.Xmin", then result JSON, then log timestamps
        wall_min = None
        wm = re.search(r'after (\d+\.?\d*)min', log_text)
        if wm:
            wall_min = float(wm.group(1))
        else:
            # Try result JSON by matching exp combo from dir name
            combo_key = "+".join(sorted(name.split("_STRING")[0].split("+")))
            if combo_key in result_json_wall:
                wall_min = result_json_wall[combo_key]
            else:
                # Fall back to log timestamps
                wall_min = _wall_from_timestamps(log_text)

        results[name] = (outcome, wall_min)

    return results


def parse_combo(dirname):
    """Extract sorted experiment names from directory name like 'GPR124_OE+LATS2_OE_STRING...'"""
    parts = dirname.split("_STRING")[0]
    exps = parts.split("+")
    return tuple(sorted(exps))


# ── Collect all data ──────────────────────────────────────────────────────
all_results = []  # list of {condition_idx, combo, outcome, wall_min}
all_combos = set()

for ci, cond in enumerate(CONDITIONS):
    results = classify_from_logs(cond["log_dir"], cond["output_dir"])
    for dirname, (outcome, wall_min) in results.items():
        combo = parse_combo(dirname)
        all_combos.add(combo)
        all_results.append({
            "cond": ci,
            "combo": combo,
            "outcome": outcome,
            "wall_min": wall_min,
        })

# Sort combos: by size, then alphabetically
combos_sorted = sorted(all_combos, key=lambda c: (len(c), c))
combo_idx = {c: i for i, c in enumerate(combos_sorted)}

# ── Build matrix ──────────────────────────────────────────────────────────
n_rows = len(combos_sorted)
n_cols = len(CONDITIONS)
M = np.full((n_rows, n_cols), NOT_RUN, dtype=int)
W = np.full((n_rows, n_cols), np.nan)

for r in all_results:
    i = combo_idx[r["combo"]]
    j = r["cond"]
    M[i, j] = r["outcome"]
    if r["wall_min"] is not None:
        W[i, j] = r["wall_min"]

# ── Row labels ────────────────────────────────────────────────────────────
row_labels = []
for combo in combos_sorted:
    short = " + ".join(SHORT.get(e, e) for e in combo)
    row_labels.append(f"({len(combo)}) {short}")

# ── Plot ──────────────────────────────────────────────────────────────────
fig_h = max(4, n_rows * 0.38 + 1.5)
fig, ax = plt.subplots(figsize=(8, fig_h))

# Build RGB array
cmap_data = np.zeros((n_rows, n_cols, 3))
for i in range(n_rows):
    for j in range(n_cols):
        c = COLORS[M[i, j]]
        cmap_data[i, j] = [int(c[1:3], 16)/255, int(c[3:5], 16)/255, int(c[5:7], 16)/255]

ax.imshow(cmap_data, aspect="auto", interpolation="nearest")

# Group separators between combo sizes
prev_size = len(combos_sorted[0])
for i, combo in enumerate(combos_sorted):
    if len(combo) != prev_size:
        ax.axhline(i - 0.5, color="black", linewidth=1.2)
    prev_size = len(combo)

# Cell annotations: wall time or outcome symbol
for i in range(n_rows):
    for j in range(n_cols):
        if M[i, j] == NOT_RUN:
            ax.text(j, i, "—", ha="center", va="center", fontsize=9, color="#999")
        elif M[i, j] == SUCCESS:
            txt = f"{W[i,j]:.0f}m" if not np.isnan(W[i,j]) else "OK"
            ax.text(j, i, txt, ha="center", va="center", fontsize=7,
                    color="white", fontweight="bold")
        elif M[i, j] == NO_SOL:
            txt = f"{W[i,j]:.0f}m" if not np.isnan(W[i,j]) else "X"
            ax.text(j, i, txt, ha="center", va="center", fontsize=7, color="white")
        elif M[i, j] == CRASH:
            ax.text(j, i, "ERR", ha="center", va="center", fontsize=7, color="white")

# Axes
ax.set_xticks(range(n_cols))
ax.set_xticklabels([c["name"] for c in CONDITIONS], fontsize=9, ha="center")
ax.xaxis.set_ticks_position("top")
ax.xaxis.set_label_position("top")
ax.set_yticks(range(n_rows))
ax.set_yticklabels(row_labels, fontsize=8)
ax.set_ylabel("Experiment combination")

# Title
total = sum(1 for r in all_results if r["outcome"] != NOT_RUN)
solved = sum(1 for r in all_results if r["outcome"] == SUCCESS)
ax.set_title(
    "NORDic Fix Verification — Source PKN, STRING=0.6, maxclause=3\n"
    f"{total} runs total, {solved} solved  |  cell = run duration (minutes)",
    fontsize=10, pad=40,
)

# Legend
legend_handles = [
    mpatches.Patch(color=COLORS[SUCCESS], label="SOLVED"),
    mpatches.Patch(color=COLORS[NO_SOL],  label="NO_SOLUTION"),
    mpatches.Patch(color=COLORS[TIMEOUT], label="TIMEOUT"),
    mpatches.Patch(color=COLORS[CRASH],   label="CRASH / ERROR"),
    mpatches.Patch(color=COLORS[NOT_RUN], label="not run"),
]
ax.legend(handles=legend_handles, loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=8)

plt.tight_layout()
out_path = OUT_DIR / "fix_verification_grid.png"
plt.savefig(out_path, dpi=200, bbox_inches="tight")
print(f"Saved: {out_path}")

# ── Summary table ─────────────────────────────────────────────────────────
print()
print(f"{'Condition':<30} {'Runs':<6} {'SOLVED':<8} {'NO_SOL':<9} {'ERR':<5}")
print("-" * 60)
for ci, cond in enumerate(CONDITIONS):
    mask = [r for r in all_results if r["cond"] == ci and r["outcome"] != NOT_RUN]
    s = sum(1 for r in mask if r["outcome"] == SUCCESS)
    n = sum(1 for r in mask if r["outcome"] == NO_SOL)
    e = sum(1 for r in mask if r["outcome"] in (CRASH, TIMEOUT))
    print(f"{cond['name'].replace(chr(10), ' '):<30} {len(mask):<6} {s:<8} {n:<9} {e:<5}")
