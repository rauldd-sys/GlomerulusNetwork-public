"""Pre-binarize a merged counts matrix into a NORDic experiments CSV.

Generic version — not tied to a specific normalization. Any counts matrix
following the `{exp_name}_{sample_id}` prefixed-column convention works.

For each experiment in the active config, slices its columns from the merged
matrix, runs NORDic's binarize_experiments at the requested threshold, then
collapses replicates to a single condition signature and a single initial
(control) signature via the majority-vote `collapse_signature`.

Output: a NORDic-format CSV with metadata rows + gene rows, ready for
NORDic_inference.py to consume with BINARIZE=False.

Example (defaults reproduce the ComBat-Seq + bin=0.25 run):

    PYTHONPATH=$(pwd)/nordic-pkg/src .venv/bin/python \\
        GlomerulusNetwork/src/02_experiment_dataset/prebinarize_experiments.py

Other invocations:

    # different threshold:
    prebinarize_experiments.py --threshold 0.15
    # different counts source:
    prebinarize_experiments.py --counts data/podocyte_data/other_counts.csv
    # different cell type (requires a configs/<name>.py to exist):
    prebinarize_experiments.py --config glomerulus
"""

from __future__ import annotations

import argparse
import importlib
import sys
import warnings
from pathlib import Path

import pandas as pd
from NORDic.UTILS.utils_state import binarize_experiments  # type: ignore

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from glomerulus.collapse import collapse_signature  # noqa: E402
from glomerulus.nordic_format import METADATA_ROWS  # noqa: E402


PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = PROJECT_ROOT / "data" / "podocyte_data"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--counts",
        type=Path,
        default=DATA_DIR / "combat_normalized_counts.csv",
        help="Merged counts matrix with {exp_name}_{sample_id} columns.",
    )
    p.add_argument(
        "--threshold",
        type=float,
        default=0.25,
        help="zeta passed to NORDic binarize_experiments (same value for all experiments).",
    )
    p.add_argument(
        "--output",
        type=Path,
        default=None,
        help="Output CSV path. Default: data/podocyte_data/experiments_{counts_stem}_bin{thres}.csv",
    )
    p.add_argument(
        "--config",
        type=str,
        default="podocyte",
        help="Name of the cell-type config under configs/. Default: podocyte.",
    )
    args = p.parse_args()
    if args.output is None:
        args.output = DATA_DIR / f"experiments_{args.counts.stem}_bin{args.threshold}.csv"
    return args


def main() -> None:
    args = parse_args()

    # Load config
    cfg_mod = importlib.import_module(f"configs.{args.config}")
    EXPERIMENTS = cfg_mod.EXPERIMENTS

    print(f"Config:    configs.{args.config} ({len(EXPERIMENTS)} experiments)")
    print(f"Counts:    {args.counts}")
    print(f"Threshold: {args.threshold}")
    print(f"Output:    {args.output}")
    print()

    if not args.counts.exists():
        raise FileNotFoundError(f"Counts file not found: {args.counts}")

    # Load merged counts matrix
    full_df = pd.read_csv(args.counts, index_col=0).apply(pd.to_numeric, errors="coerce")
    full_df = full_df[full_df.index.notna() & (full_df.index != "")]
    print(f"Loaded counts: {full_df.shape[0]} genes x {full_df.shape[1]} samples")
    print()

    # Per-experiment binarization
    condition_signatures: list[pd.Series] = []
    initial_signatures: list[pd.Series] = []
    for exp_name, exp_cfg in EXPERIMENTS.items():
        ctrl_cols = [f"{exp_name}_{c}" for c in exp_cfg["controls"]]
        treated_cols = [f"{exp_name}_{c}" for c in exp_cfg["treated"]]
        cols = ctrl_cols + treated_cols
        missing = [c for c in cols if c not in full_df.columns]
        if missing:
            raise KeyError(f"{exp_name}: missing columns in counts matrix: {missing}")

        print(f"Binarizing {exp_name:<12s} zeta={args.threshold} "
              f"({len(ctrl_cols)} ctrl + {len(treated_cols)} treated)")
        expr_df = full_df[cols].copy()

        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            binary_all = binarize_experiments(
                expr_df.astype(float), thres=args.threshold, njobs=1
            )

        cond_name = f"{exp_cfg['perturbed']}_{exp_cfg['perturbation']}_{exp_cfg['cell_line']}"
        sig = collapse_signature(binary_all, treated_cols).rename(cond_name)
        condition_signatures.append(sig)

        initial_name = f"initial_{cond_name}"
        ctrl_sig = collapse_signature(binary_all, ctrl_cols).rename(initial_name)
        initial_signatures.append(ctrl_sig)

        n_det = int(sig.notna().sum())
        n_up = int((sig == 1).sum())
        n_dn = int((sig == 0).sum())
        print(f"    determinate={n_det:>5}  up={n_up:>5}  down={n_dn:>5}")
    print()

    # Assemble gene table: interleave initial + condition per experiment, outer join
    # so genes present only in some experiments still appear.
    gene_df = pd.DataFrame()
    for init_sig, cond_sig in zip(initial_signatures, condition_signatures):
        if gene_df.empty:
            gene_df = pd.DataFrame({init_sig.name: init_sig, cond_sig.name: cond_sig})
        else:
            gene_df = gene_df.join(init_sig, how="outer").join(cond_sig, how="outer")
    gene_df.index.name = "Gene"

    # Build NORDic metadata rows
    all_cols = list(gene_df.columns)
    meta = pd.DataFrame(index=METADATA_ROWS, columns=all_cols)
    for exp_cfg in EXPERIMENTS.values():
        cond_name = f"{exp_cfg['perturbed']}_{exp_cfg['perturbation']}_{exp_cfg['cell_line']}"
        initial_name = f"initial_{cond_name}"
        meta.loc["annotation", initial_name] = "1"
        meta.loc["perturbed", initial_name] = "None"
        meta.loc["perturbation", initial_name] = "None"
        meta.loc["cell_line", initial_name] = exp_cfg["cell_line"]
        meta.loc["sigid", initial_name] = initial_name

        meta.loc["annotation", cond_name] = "2"
        meta.loc["perturbed", cond_name] = exp_cfg["perturbed"]
        meta.loc["perturbation", cond_name] = exp_cfg["perturbation"]
        meta.loc["cell_line", cond_name] = exp_cfg["cell_line"]
        meta.loc["sigid", cond_name] = cond_name
    meta.index.name = "Gene"

    out_df = pd.concat([meta, gene_df])

    # Convert gene cells: determinate → "0"/"1" strings, NaN → "" (NORDic expects)
    gene_mask = ~out_df.index.isin(METADATA_ROWS)
    gene_data = out_df.loc[gene_mask].copy()
    for col in gene_data.columns:
        gene_data[col] = gene_data[col].map(
            lambda x: str(int(x)) if pd.notna(x) else ""
        )
    out_df.loc[gene_mask] = gene_data

    args.output.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(args.output)
    print(f"Wrote {args.output}")
    print(f"  {out_df.shape[0]} rows x {out_df.shape[1]} cols "
          f"({len(METADATA_ROWS)} metadata + {out_df.shape[0] - len(METADATA_ROWS)} genes)")


if __name__ == "__main__":
    main()
