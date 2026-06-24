#!/usr/bin/env python
"""nordic_runner.py — single-run NORDic inference CLI.

Thin wrapper over :func:`glomerulus.orchestration.run_inference_core`.
All binarization, signature collapsing, watchdog, output parsing and
result-JSON writing happens inside that single canonical module — this
script only translates CLI flags into a params dict and appends a row
to ``runs/README.md`` after each run.

Usage:
    uv run python nordic_runner.py --string_score 0.8 --bin_threshold 0.25
    uv run python nordic_runner.py --dry_run --string_score 0.9 --bin_threshold 0.25
    uv run python nordic_runner.py --include_exps VASN_KD,LATS2_OE \\
        --string_score 0.5 --bin_threshold 0.25
"""

from __future__ import annotations

import argparse
import sys
from datetime import datetime
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parents[1]
OUTPUT_BASE = PROJECT_ROOT.parent / "InferenceExp"
RUNS_DIR = SCRIPT_DIR / "runs_sweep_corr_pkn"

# Edit this string to change the run-result JSON prefix:
# files become RUNS_DIR/{RUN_LOG_PREFIX}_{run_id}.json.
RUN_LOG_PREFIX = "run"

sys.path.insert(0, str(PROJECT_ROOT / "src"))
from glomerulus.configs.podocyte import (  # noqa: E402
    EXPERIMENTS,
    DISEASE_CIDS,
    TAXON_ID,
)
from glomerulus.orchestration import run_inference_core  # noqa: E402


# ---------------------------------------------------------------------------
# Output directory naming (kept for backwards-compatible run-result paths)
# ---------------------------------------------------------------------------
def build_dir_name(p: dict) -> str:
    exp_suffix = (
        "_" + "+".join(sorted(p["include_exps"]))
        if p.get("include_exps") else ""
    )
    return (
        f"podocyte{exp_suffix}"
        f"_sweep"
        f"_STRING{p['string_score']}"
        f"_tau0_filtT"
        f"_conn{'T' if p['connected'] else 'F'}"
        f"_iscale{p['iscale']}"
        f"_bin{p['bin_threshold']}"
        f"_lim100_exactF"
        f"_maxcl{p['maxclause']}"
        f"_DS3_CL3_GT1"
        f"_seed{p['seed']}"
    )


# ---------------------------------------------------------------------------
# README.md append (runner-specific markdown log)
# ---------------------------------------------------------------------------
def update_run_log(result: dict) -> None:
    RUNS_DIR.mkdir(parents=True, exist_ok=True)
    readme = RUNS_DIR / "README.md"
    if not readme.exists():
        readme.write_text(
            "# NORDic Parameter Sweep - Run Log\n\n"
            "| Run ID | Date | STRING | Bin | MaxCl | Outcome | Nodes | "
            "Edges | +/- | Time (min) | Notes |\n"
            "|--------|------|--------|-----|-------|---------|-------|"
            "-------|-----|------------|-------|\n"
        )

    p = result["params"]
    stats = result.get("network_stats") or {}
    wall = result.get("wall_time_seconds") or 0
    wall_str = f"{wall / 60:.1f}" if wall else "-"
    pos = stats.get("positive_edges", "-")
    neg = stats.get("negative_edges", "-")
    pm = f"+{pos}/-{neg}" if pos != "-" else "-"
    notes = (result.get("error") or "").strip()
    if stats.get("nontrivial_functions"):
        notes = (notes + f" {stats['nontrivial_functions']} nontrivial fns").strip()

    row = (
        f"| {result['run_id']} | "
        f"{result.get('start_time', '-')[:10]} | "
        f"{p['string_score']} | {p['bin_threshold']} | {p['maxclause']} | "
        f"{result['outcome']} | "
        f"{stats.get('nodes', '-')} | {stats.get('edges', '-')} | {pm} | "
        f"{wall_str} | {notes} |\n"
    )
    with open(readme, "a") as f:
        f.write(row)


# ---------------------------------------------------------------------------
# Dry-run input validation (skips actually running NORDic)
# ---------------------------------------------------------------------------
def dry_run(args) -> dict:
    network_fname = PROJECT_ROOT / "data" / "podocyte_data" / "network_w_pert.tsv"
    credentials_dir = PROJECT_ROOT / "credentials"
    lincs_dir = PROJECT_ROOT / "data" / "lincs"
    counts_dir = PROJECT_ROOT / "data" / "podocyte_data" / "normalized_counts"

    missing = []
    for path in (network_fname, lincs_dir, counts_dir):
        if not path.exists():
            missing.append(str(path))
    for name in ("credentials_DISGENET.txt", "credentials_STRING.txt",
                 "credentials_LINCS.txt"):
        if not (credentials_dir / name).exists():
            missing.append(str(credentials_dir / name))
    exp_names = (args.include_exps.split(",") if args.include_exps
                 else list(EXPERIMENTS.keys()))
    for n in exp_names:
        if n not in EXPERIMENTS:
            missing.append(f"unknown experiment '{n}'")
            continue
        f = counts_dir / EXPERIMENTS[n]["file"]
        if not f.exists():
            missing.append(str(f))

    if missing:
        print("DRY RUN failed - missing:", *missing, sep="\n  ")
        return {"outcome": "DRY_RUN_FAIL"}
    print("DRY RUN OK - all inputs validated")
    return {"outcome": "DRY_RUN_OK"}


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def parse_args():
    p = argparse.ArgumentParser(description="NORDic Network Inference - single run")
    p.add_argument("--string_score", type=float, required=True)
    p.add_argument("--bin_threshold", type=float, required=True)
    p.add_argument("--maxclause", type=int, default=3)
    p.add_argument("--iscale", type=float, default=None)
    p.add_argument("--connected", action="store_true", default=True)
    p.add_argument("--no-connected", dest="connected", action="store_false")
    p.add_argument("--seed", type=int, default=123456)
    p.add_argument("--timeout_hours", type=float, default=6.0)
    p.add_argument("--max_memory_gb", type=float, default=32.0)
    p.add_argument("--grounding_timeout_min", type=float, default=30.0)
    p.add_argument("--dry_run", action="store_true")
    p.add_argument("--include_exps", type=str, default=None,
                   help="Comma-separated experiment names (default: all)")
    p.add_argument("--use_combat", action="store_true",
                   help="Read ComBat-corrected counts matrix instead of "
                        "per-experiment normalized counts")
    return p.parse_args()


EXIT_CODES = {
    "SUCCESS": 0, "DRY_RUN_OK": 0, "DEGENERATE": 0, "COMPLETED_NO_BNET": 0,
    "NO_SOLUTION": 1,
    "TIMEOUT": 2, "GROUNDING_TIMEOUT": 2,
    "CLASP_OVERFLOW": 3, "CLASP_OVERFLOW_ALT": 3, "MEMORY_EXCEEDED": 3,
    "ERROR": 4, "DRY_RUN_FAIL": 4,
    "INTERRUPTED": 5,
}


def main():
    args = parse_args()

    if args.dry_run:
        result = dry_run(args)
        sys.exit(EXIT_CODES.get(result["outcome"], 4))

    exp_names = (args.include_exps.split(",") if args.include_exps
                 else list(EXPERIMENTS.keys()))
    selected = {k: EXPERIMENTS[k] for k in exp_names}

    dir_params = {
        "include_exps": args.include_exps.split(",") if args.include_exps else None,
        "string_score": args.string_score, "iscale": args.iscale,
        "connected": args.connected, "bin_threshold": args.bin_threshold,
        "maxclause": args.maxclause, "seed": args.seed,
    }
    output_dir = OUTPUT_BASE / build_dir_name(dir_params)

    combat_path = (
        PROJECT_ROOT / "data" / "podocyte_data" / "combat_normalized_counts.csv"
        if args.use_combat else None
    )

    params = {
        "experiments": selected,
        "exp_names": exp_names,
        "string_score": args.string_score,
        "bin_threshold": args.bin_threshold,
        "maxclause": args.maxclause,
        "seed": args.seed,
        "iscale": args.iscale,
        "connected": args.connected,
        "binarize_mode": "combat" if args.use_combat else "per_exp",
        "combat_path": combat_path,
        "taxon_id": TAXON_ID,
        "disease_cids": DISEASE_CIDS,
        "network_file": PROJECT_ROOT / "data" / "podocyte_data" / "network_w_pert.tsv",
        "credentials_dir": PROJECT_ROOT / "credentials",
        "lincs_dir": PROJECT_ROOT / "data" / "lincs",
        "counts_dir": PROJECT_ROOT / "data" / "podocyte_data" / "normalized_counts",
        "output_dir": output_dir,
        "results_dir": RUNS_DIR,
        "timeout_hours": args.timeout_hours,
        "max_memory_gb": args.max_memory_gb,
        "grounding_timeout_min": args.grounding_timeout_min,
        "run_log_prefix": RUN_LOG_PREFIX,
    }

    result = run_inference_core(params)
    update_run_log(result)
    sys.exit(EXIT_CODES.get(result["outcome"], 4))


if __name__ == "__main__":
    main()
