#!/usr/bin/env python
"""
autonomous_sweep.py — Fully autonomous network discovery controller.

Runs all experiment combinations x STRING scores (0.8->0.5) with mixed
binarization modes: each experiment can use NORDic (threshold 0.25) or
DESeq2 (statistically validated DEGs as biological ground truth).
NORDic binarization is preferred.

Each experiment gets its own cell_line (Pod1..Pod5) so NORDic pairs
initial and condition signatures per-experiment. Each experiment
contributes a condition + initial pair. For DESeq2 experiments, the
initial is the Control column from experiments_DESeq2.csv (repeated
per experiment with its unique cell_line).

Strategy (autonomous early-stopping):
  - Try largest combo size first (5, 4, 3, 2, 1)
  - For each combo size, sweep STRING scores (0.8 -> 0.5)
  - For each STRING score, try binarization modes:
      * All NORDic first (preferred)
      * Then mixed: 1 DESeq2 experiment, rest NORDic
      * Then 2 DESeq2, etc.
      * Then all DESeq2
  - If success found for a binarization mode -> stop trying more DESeq2
  - If success found for a combo size -> stop trying smaller sizes

All results logged to runs/ and a final report to runs/FINAL_REPORT.md.

Usage:
    cd GlomerulusNetwork/src/03_network_inference
    nohup uv run python autonomous_sweep.py > autonomous_sweep.log 2>&1 &
"""

import json
import os
import sys
import time
import traceback
from datetime import datetime
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

# Ensure the editable NORDic install (nordic-pkg/src layout at the
# stage_IBENS repo root) is on sys.path. uv's .pth processing has been
# unreliable in this workspace, so set this explicitly.
_nordic_src = SCRIPT_DIR.parents[3] / "nordic-pkg" / "src"
if _nordic_src.exists():
    sys.path.insert(0, str(_nordic_src))

from glomerulus.configs.podocyte import (  # noqa: E402
    EXPERIMENTS,
    TAXON_ID,
    DISEASE_CIDS,
)
from glomerulus.orchestration import log, run_inference_core  # noqa: E402

# Edit this string to change the run-result JSON prefix:
# files become RUNS_DIR/{RUN_LOG_PREFIX}_{run_id}.json.
RUN_LOG_PREFIX = "run_mixed"

# Override output root for this sweep — results land in SweepBin_STRING05/
# (sibling of InferenceExp/, so manual nordic_runner runs stay separate).
OUTPUT_BASE = PROJECT_ROOT.parent / "Filtered_Corr_Network_Runs"
OUTPUT_BASE.mkdir(parents=True, exist_ok=True)

# Isolated run-log directory for this sweep — this is a NEW prior network
# (filtered_network_total_0.077.tsv), so cached run_mixed_*.json files from
# previous networks must NOT be reused as completion markers.
RUNS_DIR = SCRIPT_DIR / "runs_filtered_corr_0077"
RUNS_DIR.mkdir(parents=True, exist_ok=True)

# ============================================================
# Sweep parameters
# ============================================================
STRING_SCORES = [0.5]
BIN_THRESHOLDS = [0.5, 0.25, 0.2, 0.15, 0.1]
MAXCLAUSE = 3
SEED = 123456
TIMEOUT_HOURS = 3
MAX_MEMORY_GB = 32
GROUNDING_TIMEOUT_MIN = 30

# DESeq2 binarized experiments file (4 experiments + Control)
DESEQ2_FILE = PROJECT_ROOT / "data" / "podocyte_data" / "experiments_DESeq2.csv"

# Mapping: experiment name -> column name in experiments_DESeq2.csv
DESEQ2_COL_MAP = {
    "VASN_KD": "PARCC",
    "LATS2_OE": "LATS2",
    "RARRES1_OE": "RARRES1_OE",
    "GPR124_OE": "GPR124_OE",
}

# Paths
NETWORK_FILE = (
    PROJECT_ROOT / "data" / "podocyte_data" / "filtered_network_total_0.077.tsv"
)
CREDENTIALS_DIR = PROJECT_ROOT / "credentials"
LINCS_DIR = PROJECT_ROOT / "data" / "lincs"


# ============================================================
# Build output directory name
# ============================================================
def build_dir_name(all_exps, deseq_exps, string_score, bin_threshold):
    """Build descriptive output directory name."""
    exp_tag = "+".join(sorted(all_exps))
    if not deseq_exps:
        mode_tag = "_allNORDic"
    elif set(deseq_exps) == set(all_exps):
        mode_tag = "_allDESeq2"
    else:
        mode_tag = "_DESeq2_" + "_".join(sorted(deseq_exps))

    return (
        f"podocyte_{exp_tag}{mode_tag}"
        f"_STRING{string_score}"
        f"_tau0_filtT_connF_iscaleNone"
        f"_bin{bin_threshold}"
        f"_lim100_exactF"
        f"_maxcl{MAXCLAUSE}"
        f"_DS3_CL3_GT1"
        f"_seed{SEED}"
    )


# ============================================================
# Run inference with mixed binarization
# ============================================================
def run_mixed_inference(all_exps, deseq_exps, string_score, bin_threshold):
    """Single inference run as called from the autonomous-sweep main loop.

    Thin shell over :func:`glomerulus.orchestration.run_inference_core`.
    Builds the params dict and dispatches; all binarization, signature
    collapsing, watchdog, output parsing and result-JSON writing happens
    inside that single canonical module.
    """
    deseq_overrides = {e: DESEQ2_COL_MAP[e] for e in deseq_exps}
    output_dir = OUTPUT_BASE / build_dir_name(
        all_exps, deseq_exps, string_score, bin_threshold
    )

    params = {
        "experiments": {k: EXPERIMENTS[k] for k in all_exps},
        "exp_names": list(all_exps),
        "deseq_overrides": deseq_overrides,
        "deseq_file": DESEQ2_FILE,
        "string_score": string_score,
        "bin_threshold": bin_threshold,
        "maxclause": MAXCLAUSE,
        "seed": SEED,
        "iscale": None,
        "connected": False,
        "binarize_mode": "per_exp",
        "taxon_id": TAXON_ID,
        "disease_cids": DISEASE_CIDS,
        "network_file": NETWORK_FILE,
        "credentials_dir": CREDENTIALS_DIR,
        "lincs_dir": LINCS_DIR,
        "counts_dir": PROJECT_ROOT / "data" / "podocyte_data" / "normalized_counts",
        "output_dir": output_dir,
        "results_dir": RUNS_DIR,
        "timeout_hours": TIMEOUT_HOURS,
        "max_memory_gb": MAX_MEMORY_GB,
        "grounding_timeout_min": GROUNDING_TIMEOUT_MIN,
        "run_log_prefix": RUN_LOG_PREFIX,
    }
    return run_inference_core(params)


# ============================================================
# Schema helpers (legacy + new orchestration both supported)
# ============================================================
def _params_exps(p):
    """List of experiment names from a result['params'] dict (either schema)."""
    return list(p.get("exp_names") or p.get("include_exps") or [])


def _params_deseq(p):
    """List of DESeq2-overridden experiment names from result['params']."""
    raw = p.get("deseq_overrides")
    if raw is None:
        raw = p.get("deseq_exps") or []
    if isinstance(raw, dict):
        return list(raw.keys())
    return list(raw)


# ============================================================
# Skip / completed run tracking
# ============================================================
def find_completed_runs():
    """Find completed runs from this sweep only ({RUN_LOG_PREFIX}_*.json).

    Reads both the legacy schema (`params.include_exps`, `params.deseq_exps`)
    and the new orchestration schema (`params.exp_names`,
    `params.deseq_overrides`) so resuming a sweep that started before the
    refactor still works.
    """
    RUNS_DIR.mkdir(parents=True, exist_ok=True)
    completed = {}
    for f in RUNS_DIR.glob(f"{RUN_LOG_PREFIX}_*.json"):
        try:
            with open(f) as fh:
                data = json.load(fh)
            p = data.get("params", {})

            exp_list = p.get("exp_names") or p.get("include_exps")
            exps = tuple(sorted(exp_list or list(EXPERIMENTS.keys())))

            deseq_raw = p.get("deseq_overrides")
            if deseq_raw is None:
                deseq_raw = p.get("deseq_exps") or []
            if isinstance(deseq_raw, dict):
                deseq = tuple(sorted(deseq_raw.keys()))
            else:
                deseq = tuple(sorted(deseq_raw))

            key = (p.get("string_score"), p.get("bin_threshold"), exps, deseq)
            completed[key] = data
        except (json.JSONDecodeError, KeyError, TypeError, OSError, TimeoutError):
            continue
    return completed


# ============================================================
# Report
# ============================================================
def write_report(all_results):
    """Write a comprehensive final report."""
    report_path = RUNS_DIR / "FINAL_REPORT.md"

    lines = [
        "# Autonomous Network Discovery — Final Report",
        "",
        "Generated: %s" % datetime.now().isoformat(),
        "",
        "## Sweep Parameters",
        "- STRING scores: %s" % STRING_SCORES,
        "- Bin thresholds: %s (NORDic only)" % BIN_THRESHOLDS,
        "- Max clause: %d" % MAXCLAUSE,
        "- Binarization modes: NORDic (preferred) + DESeq2 GT combinations",
        "- Per-experiment cell_lines: "
        + ", ".join(f"{e}={EXPERIMENTS[e]['cell_line']}" for e in EXPERIMENTS),
        "",
        "## Summary of All Runs",
        "",
        "| Phase | Experiments | DESeq2 Exps | STRING | Bin | Outcome | Nodes | Edges | +/- | Nontrivial | Time |",
        "|-------|-------------|-------------|--------|-----|---------|-------|-------|-----|------------|------|",
    ]

    successes = []
    for r in all_results:
        p = r["params"]
        stats = r.get("network_stats") or {}
        wall = r.get("wall_time_seconds", 0)
        wall_str = "%.1fmin" % (wall / 60) if wall else "-"

        exps = _params_exps(p)
        exp_str = "+".join(sorted(exps)) if exps else "all5"
        deseq = _params_deseq(p)
        deseq_str = "+".join(sorted(deseq)) if deseq else "none"

        pos = stats.get("positive_edges", "-")
        neg = stats.get("negative_edges", "-")
        pm = "+%s/-%s" % (pos, neg) if pos != "-" else "-"
        nt = stats.get("nontrivial_functions", "-")
        phase = r.get("phase", "?")

        lines.append(
            "| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |"
            % (
                phase,
                exp_str,
                deseq_str,
                p["string_score"],
                p.get("bin_threshold", "-"),
                r["outcome"],
                stats.get("nodes", "-"),
                stats.get("edges", "-"),
                pm,
                nt,
                wall_str,
            )
        )

        if r["outcome"] in ("SUCCESS", "DEGENERATE"):
            successes.append(r)

    lines.extend(["", "## Best Networks Found", ""])
    if successes:
        best = max(
            successes,
            key=lambda r: (
                len(_params_exps(r["params"]) or list(EXPERIMENTS.keys())),
                r.get("network_stats", {}).get("nontrivial_functions", 0),
            ),
        )
        bp = best["params"]
        bs = best.get("network_stats", {})

        exps = _params_exps(bp)
        exp_str = "+".join(sorted(exps)) if exps else "all5"
        deseq = _params_deseq(bp)
        deseq_str = "+".join(sorted(deseq)) if deseq else "none"

        lines.extend(
            [
                "### Best Overall Network",
                "- **Experiments**: %s" % exp_str,
                "- **DESeq2 experiments**: %s" % deseq_str,
                "- **STRING score**: %s" % bp["string_score"],
                "- **Bin threshold**: %s" % bp["bin_threshold"],
                "- **Maxclause**: %s" % bp.get("maxclause", 3),
                "- **Nodes**: %s" % bs.get("nodes", "?"),
                "- **Edges**: %s (+%s/-%s)"
                % (
                    bs.get("edges", "?"),
                    bs.get("positive_edges", "?"),
                    bs.get("negative_edges", "?"),
                ),
                "- **Nontrivial functions**: %s" % bs.get("nontrivial_functions", "?"),
                "",
            ]
        )

        # Top 5
        top5 = sorted(
            successes,
            key=lambda r: r.get("network_stats", {}).get("nontrivial_functions", 0),
            reverse=True,
        )[:5]
        lines.extend(["### Top 5 by Nontrivial Functions", ""])
        for i, r in enumerate(top5, 1):
            rp = r["params"]
            rs = r.get("network_stats", {})
            rexps = "+".join(sorted(_params_exps(rp)))
            rdeseq = "+".join(sorted(_params_deseq(rp))) or "none"
            lines.append(
                f"{i}. {rexps} (DESeq2:{rdeseq}) | STRING={rp['string_score']} | "
                f"{rs.get('nodes', '?')} nodes, {rs.get('nontrivial_functions', '?')} nontrivial"
            )
        lines.append("")
    else:
        lines.append("No successful networks found.")

    # Outcome distribution
    outcomes = {}
    for r in all_results:
        o = r["outcome"]
        outcomes[o] = outcomes.get(o, 0) + 1
    lines.extend(["## Outcome Distribution", ""])
    for o, c in sorted(outcomes.items(), key=lambda x: -x[1]):
        lines.append(f"- **{o}**: {c}")
    lines.append("")

    with open(report_path, "w") as f:
        f.write("\n".join(lines))
    log("Final report written to %s" % report_path)


# ============================================================
def main():
    log("\n" + "=" * 70)
    log("AUTONOMOUS SMART-APPROACH NETWORK DISCOVERY")
    log("Started: %s" % datetime.now().isoformat())
    log("=" * 70)
    log(f"STRING scores: {STRING_SCORES}")
    log(f"Bin thresholds: {BIN_THRESHOLDS} (NORDic experiments only)")
    log(f"Maxclause: {MAXCLAUSE}")
    log(f"DESeq2 file: {DESEQ2_FILE}")
    log(
        "Per-experiment cell_lines: "
        + ", ".join(f"{e}={EXPERIMENTS[e]['cell_line']}" for e in EXPERIMENTS)
    )

    all_results = []
    exp_names = sorted(list(EXPERIMENTS.keys()))
    completed = find_completed_runs()
    log(f"Already completed: {len(completed)} runs")

    score = STRING_SCORES[0]
    combo5 = exp_names
    ctag5 = "+".join(combo5)

    # ========== PHASE 1: Baseline sweep across all bin thresholds ==========
    log("\n" + "#" * 70)
    log("[PHASE 1] BASELINE SWEEP (5-exp all-NORDic) across all bin thresholds")
    log("#" * 70)

    baseline_outcomes = {}  # bin_threshold -> bool (success)
    for bin_threshold in BIN_THRESHOLDS:
        key5 = (score, bin_threshold, tuple(combo5), ())
        if key5 in completed:
            res5 = completed[key5]
            log(
                f"[BASELINE-SKIP] {ctag5} DESeq2=none bin={bin_threshold} -> {res5['outcome']}"
            )
            if res5 not in all_results:
                all_results.append(res5)
        else:
            log(f"\n[BASELINE-TESTING] {ctag5} DESeq2=none bin={bin_threshold}")
            res5 = run_mixed_inference(combo5, [], score, bin_threshold)
            res5["phase"] = f"Baseline-bin{bin_threshold}"
            all_results.append(res5)
            completed[key5] = res5
        baseline_outcomes[bin_threshold] = res5["outcome"] in ("SUCCESS", "DEGENERATE")

    log("\n" + "#" * 70)
    log("[PHASE 1 SUMMARY]")
    for bt in BIN_THRESHOLDS:
        log(f"  bin={bt}: {'SUCCESS' if baseline_outcomes[bt] else 'FAIL'}")
    log("#" * 70)

    # ========== PHASE 2: Ablation sweep, size-outer / bin-inner ==========
    # All 4-exp combos run across every bin first, then 3-exp across every bin,
    # then 2-exp, then 1-exp. Saboteur analysis (Branch B bins) runs after all
    # ablation sizes finish, per bin.
    log("\n" + "#" * 70)
    log("[PHASE 2] ABLATION SWEEP — size-outer, bin-inner")
    log("#" * 70)

    # Branch B presence counts, kept per-bin so saboteur analysis is bin-scoped.
    presence_counts_per_bin = {
        bt: {x: {"in_total": 0, "in_succ": 0, "out_total": 0, "out_succ": 0}
             for x in exp_names}
        for bt in BIN_THRESHOLDS
    }

    for target_amount in [4, 3, 2, 1]:
        diagnostic = target_amount <= 2
        log("\n" + "#" * 70)
        log(f"[SIZE {target_amount}-exp] sweeping every bin for each combo "
            f"({'diagnostic' if diagnostic else 'solution-hunt'})")
        log("#" * 70)

        for combo in combinations(exp_names, target_amount):
            cl = sorted(list(combo))
            ctag = "+".join(cl)

            for bin_threshold in BIN_THRESHOLDS:
                baseline_success = baseline_outcomes[bin_threshold]
                branch = "A" if baseline_success else "B"
                tag_prefix = (
                    "DIAGNOSTIC-ABL" if diagnostic
                    else ("ABLATION" if baseline_success else "SMART-ABL")
                )

                # Branch A: try n_deseq in {0, 1}. Branch B: only n_deseq=0.
                n_deseq_options = [0, 1] if baseline_success else [0]

                for n_deseq in n_deseq_options:
                    if n_deseq > target_amount:
                        continue
                    mode_label = "allNORDic" if n_deseq == 0 else "1DESeq2"

                    for deseq_subset in combinations(cl, n_deseq):
                        dl = sorted(list(deseq_subset))
                        dtag = "+".join(dl) if dl else "none"
                        key = (score, bin_threshold, tuple(cl), tuple(dl))

                        if key in completed:
                            res = completed[key]
                            res.setdefault(
                                "phase",
                                f"Ablation[{branch}]-{mode_label}-{target_amount}exps-bin{bin_threshold}",
                            )
                            if res not in all_results:
                                all_results.append(res)
                            log(
                                f"[{tag_prefix}-SKIP] {ctag} DESeq2={dtag} bin={bin_threshold} -> {res['outcome']}"
                            )
                        else:
                            log(
                                f"\n[{tag_prefix}-TESTING] {ctag} DESeq2={dtag} bin={bin_threshold}"
                            )
                            res = run_mixed_inference(cl, dl, score, bin_threshold)
                            res["phase"] = (
                                f"Ablation[{branch}]-{mode_label}-{target_amount}exps-bin{bin_threshold}"
                            )
                            all_results.append(res)
                            completed[key] = res

                        is_succ = res["outcome"] in ("SUCCESS", "DEGENERATE")
                        if is_succ and baseline_success:
                            log(f"*** SUCCESS for ablation {ctag} ({mode_label}) bin={bin_threshold}! ***")

                        # Track presence only for all-NORDic Branch B runs
                        # (these feed saboteur analysis for that bin).
                        if not baseline_success and n_deseq == 0:
                            pc = presence_counts_per_bin[bin_threshold]
                            for x in exp_names:
                                if x in cl:
                                    pc[x]["in_total"] += 1
                                    if is_succ:
                                        pc[x]["in_succ"] += 1
                                else:
                                    pc[x]["out_total"] += 1
                                    if is_succ:
                                        pc[x]["out_succ"] += 1

    # ========== PHASE 3: Saboteur analysis & reintroduction (Branch B bins) ==========
    log("\n" + "#" * 70)
    log("[PHASE 3] SABOTEUR ANALYSIS & DESeq2 REINTRODUCTION (Branch B bins)")
    log("#" * 70)

    for bin_threshold in BIN_THRESHOLDS:
        if baseline_outcomes[bin_threshold]:
            log(f"\n[bin={bin_threshold}] baseline succeeded -> skip saboteur analysis (Branch A)")
            continue

        log(f"\n--- [SABOTEUR-ANALYSIS] bin={bin_threshold} ---")
        pc_bin = presence_counts_per_bin[bin_threshold]
        saboteurs = []
        for x in exp_names:
            c = pc_bin[x]
            in_rate = c["in_succ"] / c["in_total"] if c["in_total"] else 0
            out_rate = c["out_succ"] / c["out_total"] if c["out_total"] else 0
            log(
                f"  {x}: present {c['in_succ']}/{c['in_total']} ({in_rate:.2f}), "
                f"absent {c['out_succ']}/{c['out_total']} ({out_rate:.2f})"
            )
            # Saboteur rule: out-successes >= 2 AND out-rate > in-rate
            # (single flukes don't drive reintroductions).
            if c["out_succ"] >= 2 and out_rate > in_rate:
                saboteurs.append(x)

        if not saboteurs:
            log("  No saboteur identified -> no DESeq2 reintroduction for this bin.")
            continue

        log(f"  Saboteurs identified: {saboteurs}")
        for x in saboteurs:
            dl_mixed = [x]
            key_mixed = (score, bin_threshold, tuple(combo5), tuple(dl_mixed))
            if key_mixed in completed:
                res_mixed = completed[key_mixed]
                log(f"[REINTRO-SKIP] {ctag5} DESeq2={x} bin={bin_threshold} -> {res_mixed['outcome']}")
                if res_mixed not in all_results:
                    all_results.append(res_mixed)
            else:
                log(f"\n[REINTRO-TESTING] {ctag5} DESeq2={x} bin={bin_threshold}")
                res_mixed = run_mixed_inference(combo5, dl_mixed, score, bin_threshold)
                res_mixed["phase"] = f"Saboteur-Reintroduction-bin{bin_threshold}"
                all_results.append(res_mixed)
                completed[key_mixed] = res_mixed

    # Final report
    write_report(all_results)

    successes = [r for r in all_results if r["outcome"] in ("SUCCESS", "DEGENERATE")]
    log("\n" + "=" * 70)
    log(
        f"SMART SWEEP COMPLETE: {len(all_results)} runs, {len(successes)} solutions found."
    )
    log("=" * 70)


if __name__ == "__main__":
    try:
        main()
    except Exception:
        traceback.print_exc()
        sys.exit(1)
