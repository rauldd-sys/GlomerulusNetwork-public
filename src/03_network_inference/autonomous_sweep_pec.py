#!/usr/bin/env python
"""autonomous_sweep_pec.py — PEC Boolean-network inference sweep.

A config-driven, simplified sibling of autonomous_sweep.py for the PEC cell
type. PEC has only TWO perturbation experiments (PEC_EGFR_OE mouse,
PEC_TGFB1_OE rat), so the podocyte DESeq2-ablation / saboteur machinery is not
needed: we just sweep binarization thresholds for the all-NORDic, per-experiment
binarization on the 2-experiment combo (and, in --pilot mode, run a single
threshold for local validation).

All PEC artifacts are kept strictly separate from podocyte:
  - filtered PKN  : data/pec_data/filtered_network_combatseq_FDR005.tsv
  - counts        : data/pec_data/normalized_counts_split/  (per-experiment)
  - models out    : models/PEC_Filtered_PKN/
  - run logs       : /projects/mending/Raul/Sweep_PEC_CombatSeq/

Binarization: per-experiment (mode='per_exp') — never pooled (pooled
binarization caused unsolvability in the podocyte work).

Usage:
    # single-threshold local validation run (Phase-5 gate)
    uv run python autonomous_sweep_pec.py --pilot --bin 0.2

    # full threshold sweep
    uv run python autonomous_sweep_pec.py
"""

from __future__ import annotations

import argparse
import importlib
import json
import sys
import traceback
from datetime import datetime
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

# Editable NORDic install (mirrors autonomous_sweep.py).
_nordic_src = SCRIPT_DIR.parents[3] / "nordic-pkg" / "src"
if _nordic_src.exists():
    sys.path.insert(0, str(_nordic_src))

from glomerulus.orchestration import log, run_inference_core  # noqa: E402

# Per-cell config registry (mirrors compute_independent_filter.py pattern).
CELL_CONFIGS = {
    "pec": {
        "module": "glomerulus.configs.pec",
        "network": PROJECT_ROOT / "data" / "pec_data"
                   / "filtered_network_combatseq_FDR005.tsv",
        "counts_dir": PROJECT_ROOT / "data" / "pec_data" / "normalized_counts_split",
        "output_base": PROJECT_ROOT / "models" / "PEC_Filtered_PKN",
        "runs_dir": Path("/projects/mending/Raul/Sweep_PEC_CombatSeq"),
        "knee_json": PROJECT_ROOT / "data" / "pec_data"
                     / "independent_filter_thresholds.json",
    },
    # Corrected methodology (see memories no-knee-filter + perexp-raw-counts):
    # RAW per-experiment counts (NO ComBat-seq), allzero filter only
    # (knee_json=None -> min_mean_count=0.0), and the validation/readout-extended
    # PKN filtered by per-experiment Fisher on raw counts. Kept as a separate
    # entry so the ComBat run ("pec") stays intact for comparison.
    "pec_raw": {
        "module": "glomerulus.configs.pec",
        "network": PROJECT_ROOT / "data" / "pec_data"
                   / "filtered_network_raw_perexp_FDR005.tsv",
        "counts_dir": PROJECT_ROOT / "data" / "pec_data" / "raw_counts_split",
        "output_base": PROJECT_ROOT / "models" / "PEC_Raw_Val_PKN",
        "runs_dir": Path("/projects/mending/Raul/Sweep_PEC_Raw_Val"),
        "knee_json": None,   # allzero filter only (no knee/independent filter)
    },
    # Same as pec_raw but with a LOOSER coexpression filter (FDR alpha=0.10 ->
    # 11,616 edges vs 9,036 at 0.05). More candidate regulators per node may give
    # BONESIS more freedom to solve the validation-extended PKN.
    "pec_raw_fdr010": {
        "module": "glomerulus.configs.pec",
        "network": PROJECT_ROOT / "data" / "pec_data"
                   / "filtered_network_raw_perexp_FDR010.tsv",
        "counts_dir": PROJECT_ROOT / "data" / "pec_data" / "raw_counts_split",
        "output_base": PROJECT_ROOT / "models" / "PEC_Raw_Val_FDR010_PKN",
        "runs_dir": Path("/projects/mending/Raul/Sweep_PEC_Raw_Val_FDR010"),
        "knee_json": None,   # allzero filter only
    },
}

# Sweep grid. Per-experiment binarization.
# NOTE (validation finding, 2026-05-29): with only 2 PEC experiments on the
# dense FDR-filtered PKN, bin>=0.1 over-constrains BONESIS -> NO_SOLUTION.
# The first SOLVING threshold is bin=0.05 (SUCCESS: 1116 nodes, 5514 edges,
# 705 nontrivial). Grid extended downward to bracket the solvable region.
STRING_SCORES = [0.5]
BIN_THRESHOLDS = [0.1, 0.075, 0.05, 0.04, 0.03, 0.02]
MAXCLAUSE = 3
SEED = 123456
TIMEOUT_HOURS = 3
MAX_MEMORY_GB = 32
GROUNDING_TIMEOUT_MIN = 30
RUN_LOG_PREFIX = "run_pec"


def build_dir_name(exp_tag, string_score, bin_threshold, maxclause, connected):
    return (
        f"pec_{exp_tag}_allNORDic"
        f"_STRING{string_score}"
        f"_tau0_filtT_conn{'T' if connected else 'F'}_iscaleNone"
        f"_bin{bin_threshold}"
        f"_lim100_exactF"
        f"_maxcl{maxclause}"
        f"_DS3_CL3_GT1"
        f"_seed{SEED}"
    )


def _clear_nordic_cache(output_dir: Path) -> None:
    """Remove cached NORDic intermediates so a changed PKN/threshold is honored.

    NORDic skips regeneration when EDGES_/INFLUENCES_/NETWORK/SIGNATURES/
    SOLUTIONS files already exist in the run folder, which silently reuses a
    stale prior network. Clear them before each run.
    """
    if not output_dir.exists():
        return
    patterns = ["EDGES_*", "INFLUENCES_*", "NETWORK.tsv", "SIGNATURES_*",
                "SOLUTIONS*", "PROFILES_*", "GENESET.txt", "*.asp",
                "signatures_*", "network.png", "*.png"]
    for pat in patterns:
        for f in output_dir.glob(pat):
            try:
                f.unlink()
            except OSError:
                pass


def run_one(cell_cfg, mod, exp_names, string_score, bin_threshold,
            min_mean_count=0.0, maxclause=MAXCLAUSE, connected=False):
    exp_tag = "+".join(sorted(exp_names))
    output_dir = cell_cfg["output_base"] / build_dir_name(
        exp_tag, string_score, bin_threshold, maxclause, connected
    )
    _clear_nordic_cache(output_dir)
    params = {
        "experiments": mod.EXPERIMENTS,
        "exp_names": list(exp_names),
        "deseq_overrides": {},
        "deseq_file": None,
        "string_score": string_score,
        "bin_threshold": bin_threshold,
        "maxclause": maxclause,
        "seed": SEED,
        "iscale": None,
        "connected": connected,
        "binarize_mode": "per_exp",
        "taxon_id": mod.TAXON_ID,
        "disease_cids": mod.DISEASE_CIDS,
        "network_file": cell_cfg["network"],
        "credentials_dir": PROJECT_ROOT / "credentials",
        "lincs_dir": PROJECT_ROOT / "data" / "lincs",
        "counts_dir": cell_cfg["counts_dir"],
        "output_dir": output_dir,
        "results_dir": cell_cfg["runs_dir"],
        "timeout_hours": TIMEOUT_HOURS,
        "max_memory_gb": MAX_MEMORY_GB,
        "grounding_timeout_min": GROUNDING_TIMEOUT_MIN,
        "run_log_prefix": RUN_LOG_PREFIX,
        "min_mean_count": min_mean_count,
    }
    return run_inference_core(params)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cell", choices=sorted(CELL_CONFIGS), default="pec")
    parser.add_argument("--pilot", action="store_true",
                        help="Run a single threshold (validation gate).")
    parser.add_argument("--bin", type=float, default=0.2,
                        help="Binarization threshold for --pilot (default 0.2).")
    parser.add_argument("--string-score", type=float, default=0.5)
    parser.add_argument("--no-filter", action="store_true",
                        help="Disable the independent (knee) mean-count filter.")
    parser.add_argument("--maxclause", type=int, default=MAXCLAUSE,
                        help="BONESIS max clauses (pilot). Higher = more solver "
                             "freedom (default %(default)s).")
    parser.add_argument("--connected", action="store_true",
                        help="Enforce connected edge filtering (edge_args).")
    args = parser.parse_args()

    cell_cfg = CELL_CONFIGS[args.cell]
    mod = importlib.import_module(cell_cfg["module"])
    cell_cfg["runs_dir"].mkdir(parents=True, exist_ok=True)
    cell_cfg["output_base"].mkdir(parents=True, exist_ok=True)

    # Independent-filter knee thresholds (per-experiment mean-count floor).
    # These drop low-expression dropout-noise genes that create spurious
    # determinate calls in NORDic binarization (Phase-2 knee detection).
    knee = {}
    kpath = cell_cfg.get("knee_json")
    if kpath and Path(kpath).exists() and not args.no_filter:
        knee = json.loads(Path(kpath).read_text())
        log(f"  independent filter: {knee}")
    min_mean_count = knee if knee else 0.0

    exp_names = sorted(mod.EXPERIMENTS.keys())
    log("=" * 70)
    log(f"PEC SWEEP ({args.cell})  started {datetime.now().isoformat()}")
    log(f"  experiments : {exp_names}")
    log(f"  network     : {cell_cfg['network']}")
    log(f"  counts dir  : {cell_cfg['counts_dir']}")
    log(f"  output base : {cell_cfg['output_base']}")
    log(f"  runs dir    : {cell_cfg['runs_dir']}")
    log("=" * 70)

    if not Path(cell_cfg["network"]).exists():
        raise SystemExit(f"Filtered PKN missing: {cell_cfg['network']}")

    if args.pilot:
        log(f"[PILOT] single run bin={args.bin} STRING={args.string_score} "
            f"maxclause={args.maxclause} connected={args.connected}")
        res = run_one(cell_cfg, mod, exp_names, args.string_score, args.bin,
                      min_mean_count=min_mean_count, maxclause=args.maxclause,
                      connected=args.connected)
        log(f"[PILOT] outcome = {res['outcome']}  "
            f"(wall {res.get('wall_time_seconds')}s)")
        return

    results = []
    for score in STRING_SCORES:
        for bt in BIN_THRESHOLDS:
            log(f"\n[SWEEP] bin={bt} STRING={score}")
            res = run_one(cell_cfg, mod, exp_names, score, bt,
                          min_mean_count=min_mean_count)
            res["phase"] = f"Sweep-bin{bt}"
            results.append(res)
            log(f"  -> {res['outcome']}")

    n_succ = sum(r["outcome"] in ("SUCCESS", "DEGENERATE") for r in results)
    log("\n" + "=" * 70)
    log(f"PEC SWEEP COMPLETE: {len(results)} runs, {n_succ} solutions.")
    log("=" * 70)


if __name__ == "__main__":
    try:
        main()
    except Exception:
        traceback.print_exc()
        sys.exit(1)
