#!/usr/bin/env python
"""Concatenate the per-solution Condor outputs (solbox_condor/<label>/sol_<idx>.tsv) into
SOLBOX_VALIDATION.tsv and report per-model coverage + driven/lenient summaries."""
import glob, json
import pandas as pd
GN = "/projects/mending/Raul/GlomerulusNetwork"
RES = f"{GN}/models/promising_cross_exp/solbox_condor"
files = sorted(glob.glob(f"{RES}/*/sol_*.tsv"))
parts = []
for f in files:
    try:
        d = pd.read_csv(f, sep="\t")
        if len(d):
            parts.append(d)
    except Exception:
        pass
if not parts:
    print("no per-solution files yet"); raise SystemExit
df = pd.concat(parts, ignore_index=True)
df.to_csv(f"{GN}/models/promising_cross_exp/SOLBOX_VALIDATION.tsv", sep="\t", index=False)
MODELS = json.load(open(f"{GN}/models/promising_cross_exp/SOLBOX_MODELS.json"))
print(f"collected {len(df)} solution-rows -> SOLBOX_VALIDATION.tsv")
print(f"{'model':22s} {'n':>4} {'lenient_med':>11} {'driven_med':>10} {'driven_max':>10}")
for m in MODELS:
    g = df[df.label == m["label"]]
    if not len(g):
        print(f"{m['label']:22s} {0:4d}"); continue
    print(f"{m['label']:22s} {len(g):4d} {g.lenient.median():11.0f} {g.driven_pass.median():10.0f} {g.driven_pass.max():10.0f}")
