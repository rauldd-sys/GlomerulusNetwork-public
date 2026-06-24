#!/usr/bin/env python3
"""Python port of normalize_split.R (DESeq2 median-of-ratios size-factor norm).

Reproduces normalize_split.R exactly so the pipeline does not depend on an
Rscript invocation:
  1. read the JSON config section (default 'normalize')
  2. load the integer count matrix, round, cap at int32 max
  3. DESeq2 estimateSizeFactors == median-of-ratios:
        ref_g  = geometric mean of gene g over all samples (genes with any
                 zero across samples are excluded from the median, matching
                 DESeq2's default 'ratio' estimator)
        sf_j   = median_g ( count_{g,j} / ref_g )
        norm   = count / sf_j
  4. split into per-experiment NORDic-format CSVs (5 metadata rows).

Run from src/02_experiment_dataset/norm_pipeline/ (relative paths in the JSON):
    uv run python normalize_split.py experiments_config_pec.json normalize
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

INT32_MAX = np.iinfo(np.int32).max


def estimate_size_factors(counts: pd.DataFrame) -> pd.Series:
    """DESeq2 median-of-ratios size factors (default 'ratio' estimator)."""
    log_counts = np.log(counts.where(counts > 0))
    # geometric mean per gene only over genes with no zeros (DESeq2 default)
    valid = (counts > 0).all(axis=1)
    log_geo = log_counts.loc[valid].mean(axis=1)
    ratios = log_counts.loc[valid].sub(log_geo, axis=0)
    size_factors = np.exp(ratios.median(axis=0))
    return size_factors


def main():
    cfg_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("experiments_config.json")
    section = sys.argv[2] if len(sys.argv) > 2 else "normalize"
    cfg = json.loads(cfg_path.read_text())[section]

    input_counts = Path(cfg["input_counts"])
    output_dir = Path(cfg["output_dir"])
    experiments = cfg["experiments"]

    print(f"Reading: {input_counts}")
    df = pd.read_csv(input_counts)
    df = df.set_index(df.columns[0])
    df = df.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    df = df.round().clip(upper=INT32_MAX).astype(np.int64)
    print(f"Matrix: {df.shape[0]} genes x {df.shape[1]} samples")

    all_ctrl, all_treat = [], []
    for e in experiments:
        all_ctrl += list(e["ctrl"])
        all_treat += list(e["treat"])
    all_samps = all_ctrl + all_treat
    missing = set(all_samps) - set(df.columns)
    if missing:
        raise SystemExit(f"Samples in EXPERIMENTS not in matrix: {missing}")

    sf = estimate_size_factors(df[all_samps].astype(float))
    print("Size factors: " + ", ".join(f"{s}={sf[s]:.3f}" for s in all_samps))

    norm = df[all_samps].astype(float).div(sf, axis=1)

    output_dir.mkdir(parents=True, exist_ok=True)
    meta_keys = ["annotation", "perturbed", "perturbation", "cell_line", "sigid"]
    for e in experiments:
        ctrl, treat = list(e["ctrl"]), list(e["treat"])
        samples = ctrl + treat
        n_ctrl, n_treat = len(ctrl), len(treat)
        meta = {
            "annotation": ["1"] * n_ctrl + ["2"] * n_treat,
            "perturbed": ["None"] * n_ctrl + [e["perturbed"]] * n_treat,
            "perturbation": ["None"] * n_ctrl + [e["perturbation"]] * n_treat,
            "cell_line": [e["cell_line"]] * (n_ctrl + n_treat),
            "sigid": samples,
        }
        out_path = output_dir / e["fname"]
        with open(out_path, "w") as f:
            f.write("Gene," + ",".join(samples) + "\n")
            for k in meta_keys:
                f.write(k + "," + ",".join(meta[k]) + "\n")
            sub = norm[samples]
            for gene, row in sub.iterrows():
                f.write(str(gene) + "," + ",".join(f"{v:.6f}" for v in row) + "\n")
        print(f"Written: {e['fname']}  {norm.shape[0]} genes, "
              f"{n_ctrl} ctrl + {n_treat} treated")
    print("Done.")


if __name__ == "__main__":
    main()
