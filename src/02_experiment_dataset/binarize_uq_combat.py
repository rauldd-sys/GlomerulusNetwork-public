"""Per-experiment binarization of the UQ+ComBat matrix, swept over zeta.

Reuses NORDic's threshold logic (per-gene min-max + zeta band) WITHOUT
re-quantile-normalizing — the UQ -> log2(x+pseudo) -> ComBat matrix is already
cross-sample-normalized, so a second qnorm would undo ComBat. See
``glomerulus.binarize.binarize_no_qnorm``.

For each experiment in the active config it reads that experiment's UQ+ComBat
split (Gene x Sample, plain sample names), binarizes, then collapses replicates
to a single condition signature and a single initial (control) signature via
the majority-vote ``collapse_signature``. One NORDic-format CSV is written per
zeta in the sweep grid (BINARIZE=False downstream).

zeta (``z=``) is the sweep knob and matches NORDic's threshold exactly, so these
files are directly comparable to the qnorm-based runs at the same zeta.

Example:
    PYTHONPATH=$(pwd)/src .venv/bin/python \\
        src/02_experiment_dataset/binarize_uq_combat.py \\
        --config podocyte \\
        --counts-dir data/podocyte_data/uq_combat_counts_split
"""

from __future__ import annotations

import argparse
import importlib
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from glomerulus.binarize import binarize_no_qnorm  # noqa: E402
from glomerulus.collapse import collapse_signature  # noqa: E402
from glomerulus.nordic_format import METADATA_ROWS  # noqa: E402

# Tested zeta grid (same thresholds already swept with the qnorm pipeline).
DEFAULT_ZETAS = [0.01, 0.02, 0.025, 0.03, 0.05, 0.075, 0.1, 0.2, 0.3, 0.4, 0.5]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--config", type=str, default="podocyte",
                   help="Cell config under glomerulus/configs (podocyte|pec). Default podocyte.")
    p.add_argument("--counts-dir", type=Path, required=True,
                   help="Dir of per-experiment UQ+ComBat split CSVs (Gene x Sample).")
    p.add_argument("--out-dir", type=Path, default=None,
                   help="Output dir. Default: <counts-dir>/../uq_combat_binarized.")
    p.add_argument("--out-prefix", type=str, default="uq_combat",
                   help="Filename stem: experiments_<prefix>_bin<zeta>.csv "
                        "(must match the sweep config's prebin_template). Default uq_combat.")
    p.add_argument("--zetas", type=str, default=None,
                   help="Comma-separated zeta grid. Default: the tested grid "
                        f"{DEFAULT_ZETAS}.")
    p.add_argument("--strict", action="store_true", default=True,
                   help="NORDic strict banding (default True).")
    args = p.parse_args()
    if args.out_dir is None:
        args.out_dir = args.counts_dir.parent / "uq_combat_binarized"
    args.zeta_list = (
        [float(z) for z in args.zetas.split(",")] if args.zetas else list(DEFAULT_ZETAS)
    )
    return args


def load_config(name: str):
    mod_name = name if "." in name else f"glomerulus.configs.{name}"
    cfg_mod = importlib.import_module(mod_name)
    experiments = {k: dict(v) for k, v in cfg_mod.EXPERIMENTS.items()}
    # Resolve the per-experiment split filename the same way the corr builder does:
    # podocyte uses RAW_COUNT_FILES basenames; pec uses cfg["file"] directly.
    raw_files = getattr(cfg_mod, "RAW_COUNT_FILES", None)
    if raw_files:
        for nm in experiments:
            if nm in raw_files:
                experiments[nm]["file"] = raw_files[nm]
    return experiments


def binarize_one_zeta(experiments: dict, counts_dir: Path, zeta: float,
                      strict: bool) -> pd.DataFrame:
    """Binarize every experiment at one zeta, return the NORDic-format table."""
    condition_signatures: list[pd.Series] = []
    initial_signatures: list[pd.Series] = []

    for exp_name, cfg in experiments.items():
        split_path = counts_dir / cfg["file"]
        if not split_path.exists():
            raise FileNotFoundError(f"{exp_name}: split not found: {split_path}")
        expr = pd.read_csv(split_path, index_col=0).apply(pd.to_numeric, errors="coerce")

        ctrl_cols = list(cfg["controls"])
        treat_cols = list(cfg["treated"])
        missing = [c for c in ctrl_cols + treat_cols if c not in expr.columns]
        if missing:
            raise KeyError(f"{exp_name}: missing sample columns {missing} in {split_path.name}")

        binary = binarize_no_qnorm(expr[ctrl_cols + treat_cols].astype(float),
                                   thres=zeta, strict=strict)

        cond_name = f"{cfg['perturbed']}_{cfg['perturbation']}_{cfg['cell_line']}"
        condition_signatures.append(collapse_signature(binary, treat_cols).rename(cond_name))
        initial_signatures.append(
            collapse_signature(binary, ctrl_cols).rename(f"initial_{cond_name}")
        )

    # Assemble gene table: initial + condition per experiment, outer-joined.
    gene_df = pd.DataFrame()
    for init_sig, cond_sig in zip(initial_signatures, condition_signatures):
        block = pd.DataFrame({init_sig.name: init_sig, cond_sig.name: cond_sig})
        gene_df = block if gene_df.empty else gene_df.join(block, how="outer")
    gene_df.index.name = "Gene"

    # NORDic metadata rows.
    meta = pd.DataFrame(index=METADATA_ROWS, columns=list(gene_df.columns))
    for cfg in experiments.values():
        cond_name = f"{cfg['perturbed']}_{cfg['perturbation']}_{cfg['cell_line']}"
        initial_name = f"initial_{cond_name}"
        meta.loc[:, initial_name] = ["1", "None", "None", cfg["cell_line"], initial_name]
        meta.loc[:, cond_name] = ["2", cfg["perturbed"], cfg["perturbation"],
                                  cfg["cell_line"], cond_name]
    meta.index.name = "Gene"

    out_df = pd.concat([meta, gene_df])
    # Gene cells -> "0"/"1"/"" (NORDic expects strings; NaN -> empty).
    gene_mask = ~out_df.index.isin(METADATA_ROWS)
    out_df.loc[gene_mask] = out_df.loc[gene_mask].apply(
        lambda col: col.map(lambda x: str(int(x)) if pd.notna(x) else "")
    )
    return out_df


def main() -> None:
    args = parse_args()
    experiments = load_config(args.config)
    args.out_dir.mkdir(parents=True, exist_ok=True)

    print(f"Config:    {args.config} ({len(experiments)} experiments)")
    print(f"Counts:    {args.counts_dir}")
    print(f"Out dir:   {args.out_dir}")
    print(f"Zetas:     {args.zeta_list}")
    print()

    for zeta in args.zeta_list:
        out_df = binarize_one_zeta(experiments, args.counts_dir, zeta, args.strict)
        out_path = args.out_dir / f"experiments_{args.out_prefix}_bin{zeta}.csv"
        out_df.to_csv(out_path)

        # Determinacy summary across the condition columns (excludes initial_*).
        gene_rows = out_df.loc[~out_df.index.isin(METADATA_ROWS)]
        cond_cols = [c for c in gene_rows.columns if not c.startswith("initial_")]
        det = (gene_rows[cond_cols] != "").sum().sum()
        up = (gene_rows[cond_cols] == "1").sum().sum()
        dn = (gene_rows[cond_cols] == "0").sum().sum()
        print(f"  zeta={zeta:<6} -> {out_path.name:<40} "
              f"determinate={det:>6}  up={up:>6}  down={dn:>6}")

    print("\nDone.")


if __name__ == "__main__":
    main()
