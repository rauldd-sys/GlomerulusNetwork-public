#!/usr/bin/env python3
"""Combined barplot: all thresholds × all experiments in one figure."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
from matplotlib.patches import Patch

DATA_DIR = Path("/projects/mending/Raul/GlomerulusNetwork/data/podocyte_data")
df = pd.read_csv(DATA_DIR / "binarization_gene_counts_table.csv")

EXPERIMENTS = ["VASN_KD", "LATS2_OE", "RARRES1_OE", "GPR124_OE"]
THRESHOLDS = [0.01, 0.025, 0.05, 0.10]

CONDITIONS = [
    ("raw", "no_filter", "Raw (no filter)", "#d62728"),
    ("raw", "filtered", "Raw (filtered)", "#ff9896"),
    ("combatseq", "no_filter", "CS (no filter)", "#ff7f0e"),
    ("combatseq", "filtered", "CS (filtered)", "#2ca02c"),
]

n_cond = len(CONDITIONS)

fig, axes = plt.subplots(len(THRESHOLDS), len(EXPERIMENTS), figsize=(22, 20),
                         sharey="row")

for row, t in enumerate(THRESHOLDS):
    for col, exp in enumerate(EXPERIMENTS):
        ax = axes[row, col]
        sub = df[(df["experiment"] == exp) & (df["threshold"] == t)]

        vals_up = []
        vals_down = []
        colors = []
        for source, filt, label, color in CONDITIONS:
            r = sub[(sub["source"] == source) & (sub["filter"] == filt)]
            if not r.empty:
                vals_up.append(r.iloc[0]["treat_up"])
                vals_down.append(r.iloc[0]["treat_down"])
                colors.append(color)

        x = np.arange(len(vals_up))
        ax.bar(x, vals_down, width=0.65, color=colors, alpha=0.6, edgecolor="white")
        ax.bar(x, vals_up, bottom=vals_down, width=0.65, color=colors, alpha=1.0,
               edgecolor="white")

        for i in range(len(vals_up)):
            total = vals_up[i] + vals_down[i]
            ax.text(x[i], total + max(vals_up[j]+vals_down[j] for j in range(len(vals_up)))*0.02,
                    f"{total:,}", ha="center", va="bottom", fontsize=7, fontweight="bold")

        if row == 0:
            ax.set_title(exp, fontsize=13, fontweight="bold")
        if col == 0:
            ax.set_ylabel(f"ζ = {t}\nTreated DEGs", fontsize=11, fontweight="bold")
        ax.set_xticks(x)
        ax.set_xticklabels(["Raw\nnofilt", "Raw\nfilt", "CS\nnofilt", "CS\nfilt"],
                           fontsize=7)
        ax.grid(True, axis="y", alpha=0.3)

legend_elements = [Patch(facecolor=c, label=l) for _, _, l, c in CONDITIONS]
fig.legend(handles=legend_elements, loc="upper center", ncol=4, fontsize=11,
           bbox_to_anchor=(0.5, 0.98))

fig.suptitle("Treated DEGs per experiment × binarization threshold\n"
             "Per-experiment binarization, majority-vote collapse\n"
             "(lighter = down, darker = up)",
             fontsize=15, fontweight="bold", y=1.02)
fig.tight_layout()
out = DATA_DIR / "filter_barplot_all_thresholds.png"
fig.savefig(out, dpi=150, bbox_inches="tight")
print(f"Saved: {out}")
plt.close(fig)
