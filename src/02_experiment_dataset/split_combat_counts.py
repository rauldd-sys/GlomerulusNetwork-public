#!/usr/bin/env python3
"""Split a combined ComBat-seq count matrix into per-experiment NORDic CSVs.

Reads the `combatseq_split` (or chosen) section of an experiments config and
writes one CSV per experiment: Gene header + 5 NORDic metadata rows
(annotation/perturbed/perturbation/cell_line/sigid) + gene rows, with control
samples first then treated. This is the ComBat-corrected per-experiment split
consumed by compute_independent_filter.py and the inference orchestration.

Usage:
    uv run python split_combat_counts.py \
        --config norm_pipeline/experiments_config_pec.json \
        --section combatseq_split
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
METADATA_ROWS = ["annotation", "perturbed", "perturbation", "cell_line", "sigid"]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", type=Path, required=True)
    ap.add_argument("--section", default="combatseq_split")
    args = ap.parse_args()

    cfg_path = args.config if args.config.is_absolute() else (SCRIPT_DIR / args.config)
    cfg = json.loads(cfg_path.read_text())
    sect = cfg[args.section]

    # Resolve paths relative to the config file's directory (matches the R scripts).
    base = cfg_path.parent
    in_counts = (base / sect["input_counts"]).resolve()
    out_dir = (base / sect["output_dir"]).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    mat = pd.read_csv(in_counts, index_col=0)
    print(f"Read {in_counts}  ({mat.shape[0]} genes x {mat.shape[1]} samples)")

    for exp in sect["experiments"]:
        ctrl, treat = exp["ctrl"], exp["treat"]
        cols = ctrl + treat
        missing = [c for c in cols if c not in mat.columns]
        if missing:
            raise SystemExit(f"{exp['id']}: samples missing from matrix: {missing}")
        sub = mat[cols].copy()

        meta = pd.DataFrame(
            {
                c: [
                    "1" if c in ctrl else "2",            # annotation
                    "None" if c in ctrl else exp["perturbed"],
                    "None" if c in ctrl else exp["perturbation"],
                    exp["cell_line"],
                    c,                                     # sigid
                ]
                for c in cols
            },
            index=METADATA_ROWS,
        )
        out = pd.concat([meta, sub])
        out.index.name = "Gene"
        out_path = out_dir / exp["fname"]
        out.to_csv(out_path)
        print(f"  wrote {out_path}  ({sub.shape[0]} genes, "
              f"{len(ctrl)} ctrl + {len(treat)} treated)")


if __name__ == "__main__":
    main()
