#!/usr/bin/env python
"""Unit tests for DESeq2-based binarization (all 3 init modes).

Verifies:
  1. Profile CSV integrity — columns exist, no unexpected NaN genes
  2. Init classification logic — OFF/ON/NaN assignments match raw thresholds
  3. Final state logic — DEGs flip correctly, non-DEGs = init
  4. Cross-mode consistency — same DEGs produce same final states
  5. Biological sanity — perturbed gene present, directions make sense

Usage:
    python test_deseq2_binarization.py
"""

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from glomerulus.orchestration import (
    _binarize_from_deseq2,
    _deseq2_deg_calls,
    _load_deseq2_df,
)

PADJ = 0.005
MIN_LFC = 1.5

ALL_EXPERIMENTS = {
    "Podocyte": {
        "VASN_KD": {
            "profile": "/projects/mending/Raul/GlomerulusNetwork/data/podocyte_data/deseq2_results/VASN_KD_profile.csv",
            "perturbed": "VASN",
            "perturbation": "KD",
        },
        "LATS2_OE": {
            "profile": "/projects/mending/Raul/GlomerulusNetwork/data/podocyte_data/deseq2_results/LATS2_OE_profile.csv",
            "perturbed": "LATS2",
            "perturbation": "OE",
        },
        "RARRES1_OE": {
            "profile": "/projects/mending/Raul/GlomerulusNetwork/data/podocyte_data/deseq2_results/RARRES1_OE_profile.csv",
            "perturbed": "RARRES1",
            "perturbation": "OE",
        },
        "GPR124_OE": {
            "profile": "/projects/mending/Raul/GlomerulusNetwork/data/podocyte_data/deseq2_results/GPR124_OE_profile.csv",
            "perturbed": "GPR124",
            "perturbation": "OE",
        },
    },
    "PEC": {
        "PEC_EGFR_OE": {
            "profile": "/projects/mending/Raul/GlomerulusNetwork/data/pec_data/deseq2_results/PEC_EGFR_OE_profile.csv",
            "perturbed": "EGFR",
            "perturbation": "OE",
        },
        "PEC_TGFB1_OE": {
            "profile": "/projects/mending/Raul/GlomerulusNetwork/data/pec_data/deseq2_results/PEC_TGFB1_OE_profile.csv",
            "perturbed": "TGFB1",
            "perturbation": "OE",
        },
    },
    "Glomerulus": {
        "HumanGlom_FSGS": {
            "profile": "/projects/mending/Raul/GlomerulusNetwork/data/glomerulus_data/deseq2_results/HumanGlom_FSGS_profile.csv",
            "perturbed": "FSGS",
            "perturbation": "OE",
        },
        "MouseGlom_VASN_KO": {
            "profile": "/projects/mending/Raul/GlomerulusNetwork/data/glomerulus_data/deseq2_results/MouseGlom_VASN_KO_profile.csv",
            "perturbed": "VASN",
            "perturbation": "KD",
        },
    },
}

passed = 0
failed = 0
warnings = 0


def ok(msg):
    global passed
    passed += 1
    print(f"    ✓ {msg}")


def fail(msg):
    global failed
    failed += 1
    print(f"    ✗ {msg}")


def warn(msg):
    global warnings
    warnings += 1
    print(f"    ⚠ {msg}")


def test_profile_integrity(profile_path, exp_name):
    """Check that profile CSV has all required columns and valid data."""
    df = pd.read_csv(profile_path)

    required = [
        "Gene", "ctrl_mean_norm", "dispersion", "rlog_ctrl_mean",
        "if_threshold", "baseMean", "log2FoldChange", "padj",
    ]
    for col in required:
        if col in df.columns:
            ok(f"{col} column present")
        else:
            fail(f"{col} column MISSING")
            return None

    if df["Gene"].isna().any():
        fail(f"{df['Gene'].isna().sum()} NaN gene names")
    else:
        ok("no NaN gene names")

    if df["Gene"].duplicated().any():
        fail(f"{df['Gene'].duplicated().sum()} duplicate gene names")
    else:
        ok("no duplicate genes")

    ift = df["if_threshold"].iloc[0]
    if ift > 0:
        ok(f"IF threshold = {ift:.2f} (positive)")
    else:
        fail(f"IF threshold = {ift} (should be positive)")

    ctrl = pd.to_numeric(df["ctrl_mean_norm"], errors="coerce")
    if (ctrl >= 0).all():
        ok("all ctrl_mean_norm >= 0")
    else:
        fail(f"{(ctrl < 0).sum()} negative ctrl_mean_norm values")

    disp = pd.to_numeric(df["dispersion"], errors="coerce")
    valid_disp = disp.dropna()
    if (valid_disp >= 0).all():
        ok(f"all dispersions >= 0 (median={valid_disp.median():.4f})")
    else:
        fail(f"{(valid_disp < 0).sum()} negative dispersions")

    return df


def test_init_framework(profile_path, exp_name):
    """Verify framework init classification matches raw thresholds."""
    init, _ = _binarize_from_deseq2(
        profile_path, PADJ, MIN_LFC, init_mode="framework",
    )
    profile = pd.read_csv(profile_path).set_index("Gene")

    ctrl = pd.to_numeric(profile["ctrl_mean_norm"], errors="coerce")
    disp = pd.to_numeric(profile["dispersion"], errors="coerce")
    ift = pd.to_numeric(profile["if_threshold"], errors="coerce").iloc[0]

    expected_off = ctrl < ift
    expected_on = (ctrl > 2 * ift) & (disp < 0.5)
    expected_nan = ~expected_off & ~expected_on

    actual_off = init == 0
    actual_on = init == 1
    actual_nan = init.isna()

    off_match = (expected_off == actual_off).all()
    on_match = (expected_on == actual_on).all()
    nan_match = (expected_nan == actual_nan).all()

    if off_match:
        ok(f"framework OFF: {actual_off.sum()} genes match ctrl < IF({ift:.1f})")
    else:
        fail(f"framework OFF mismatch: {(expected_off != actual_off).sum()} genes differ")

    if on_match:
        ok(f"framework ON: {actual_on.sum()} genes match ctrl > 2×IF & disp < 0.5")
    else:
        fail(f"framework ON mismatch: {(expected_on != actual_on).sum()} genes differ")

    if nan_match:
        ok(f"framework NaN: {actual_nan.sum()} genes match uncertain zone")
    else:
        fail(f"framework NaN mismatch: {(expected_nan != actual_nan).sum()} genes differ")

    return init


def test_init_rlog(profile_path, exp_name):
    """Verify rlog init classification matches quantile thresholds."""
    init, _ = _binarize_from_deseq2(
        profile_path, PADJ, MIN_LFC, init_mode="rlog",
    )

    profile = pd.read_csv(profile_path).set_index("Gene")
    rl = pd.to_numeric(profile["rlog_ctrl_mean"], errors="coerce")
    q25 = rl.quantile(0.25)
    med = rl.median()

    expected_off = rl < q25
    expected_on = rl > med

    actual_off = init == 0
    actual_on = init == 1

    if (expected_off == actual_off).all():
        ok(f"rlog OFF: {actual_off.sum()} genes match rlog < Q25({q25:.2f})")
    else:
        fail(f"rlog OFF mismatch")

    if (expected_on == actual_on).all():
        ok(f"rlog ON: {actual_on.sum()} genes match rlog > median({med:.2f})")
    else:
        fail(f"rlog ON mismatch")

    return init


def test_init_nan(profile_path, exp_name):
    """Verify nan mode: all init must be NaN."""
    init, _ = _binarize_from_deseq2(
        profile_path, PADJ, MIN_LFC, init_mode="nan",
    )

    if init.isna().all():
        ok(f"nan init: all {len(init)} genes are NaN")
    else:
        fail(f"nan init: {init.notna().sum()} genes are NOT NaN")

    return init


def test_final_state(profile_path, exp_name):
    """Verify final state logic across all 3 modes."""
    df = _load_deseq2_df(profile_path)
    sig_up, sig_down = _deseq2_deg_calls(df, PADJ, MIN_LFC)
    n_up = sig_up.sum()
    n_down = sig_down.sum()
    n_deg = n_up + n_down

    ok(f"DEGs: {n_up} UP + {n_down} DOWN = {n_deg} total (padj<{PADJ}, |lfc|>={MIN_LFC})")

    for mode in ["nan", "rlog", "framework"]:
        init, final = _binarize_from_deseq2(
            profile_path, PADJ, MIN_LFC, init_mode=mode,
        )

        # DEG UP → final=1
        if (final[sig_up] == 1).all():
            ok(f"{mode}: all {n_up} DEG UP have final=1")
        else:
            bad = (final[sig_up] != 1).sum()
            fail(f"{mode}: {bad}/{n_up} DEG UP do NOT have final=1")

        # DEG DOWN → final=0
        if (final[sig_down] == 0).all():
            ok(f"{mode}: all {n_down} DEG DOWN have final=0")
        else:
            bad = (final[sig_down] != 0).sum()
            fail(f"{mode}: {bad}/{n_down} DEG DOWN do NOT have final=0")

        # Non-DEG: final == init
        non_deg = ~sig_up & ~sig_down
        if mode == "nan":
            if final[non_deg].isna().all():
                ok(f"{mode}: all non-DEGs have final=NaN (correct for nan mode)")
            else:
                fail(f"{mode}: {final[non_deg].notna().sum()} non-DEGs are NOT NaN")
        else:
            same = (init[non_deg] == final[non_deg]) | (
                init[non_deg].isna() & final[non_deg].isna()
            )
            if same.all():
                ok(f"{mode}: all {non_deg.sum()} non-DEGs have final=init")
            else:
                fail(f"{mode}: {(~same).sum()} non-DEGs have final != init")


def test_cross_mode_deg_consistency(profile_path, exp_name):
    """All 3 modes should produce identical final states for DEGs."""
    df = _load_deseq2_df(profile_path)
    sig_up, sig_down = _deseq2_deg_calls(df, PADJ, MIN_LFC)
    degs = sig_up | sig_down

    finals = {}
    for mode in ["nan", "rlog", "framework"]:
        _, final = _binarize_from_deseq2(
            profile_path, PADJ, MIN_LFC, init_mode=mode,
        )
        finals[mode] = final[degs]

    if (finals["nan"] == finals["rlog"]).all() and (finals["nan"] == finals["framework"]).all():
        ok(f"DEG final states identical across all 3 modes ({degs.sum()} genes)")
    else:
        fail("DEG final states DIFFER across modes")


def test_perturbed_gene(profile_path, exp_name, gene, perturbation):
    """Check the perturbed gene is present and sensibly binarized."""
    df = _load_deseq2_df(profile_path)

    if gene == "FSGS":
        ok(f"perturbed gene {gene} is virtual disease node (skip)")
        return

    if gene not in df.index:
        warn(f"perturbed gene {gene} NOT in profile ({exp_name})")
        return

    ok(f"perturbed gene {gene} present in profile")

    padj_col = "padj" if "padj" in df.columns else "adj.P.Val"
    lfc_col = "log2FoldChange" if "log2FoldChange" in df.columns else "logFC"
    p = pd.to_numeric(df.loc[gene, padj_col], errors="coerce")
    l = pd.to_numeric(df.loc[gene, lfc_col], errors="coerce")

    if perturbation == "KD":
        if not pd.isna(l) and l < 0:
            ok(f"{gene} logFC={l:.2f} (negative, consistent with KD)")
        elif pd.isna(l):
            warn(f"{gene} logFC=NA (cannot verify KD direction)")
        else:
            warn(f"{gene} logFC={l:+.2f} (positive — unexpected for KD)")
    elif perturbation == "OE":
        if not pd.isna(l) and l > 0:
            ok(f"{gene} logFC={l:+.2f} (positive, consistent with OE)")
        elif pd.isna(l):
            warn(f"{gene} logFC=NA (cannot verify OE direction)")
        else:
            warn(f"{gene} logFC={l:+.2f} (negative — unexpected for OE)")


def test_no_nan_gene_name(profile_path, exp_name):
    """Ensure no gene is literally named 'nan'."""
    df = _load_deseq2_df(profile_path)
    if "nan" in df.index:
        fail(f"literal 'nan' gene found in index")
    else:
        ok("no literal 'nan' gene in index")


def run_all():
    global passed, failed, warnings

    for cell_type, exps in ALL_EXPERIMENTS.items():
        for exp_name, cfg in exps.items():
            profile_path = cfg["profile"]
            print(f"\n{'='*70}")
            print(f"  {cell_type} / {exp_name}")
            print(f"  {profile_path}")
            print(f"{'='*70}")

            print(f"\n  [Profile integrity]")
            df = test_profile_integrity(profile_path, exp_name)
            if df is None:
                print("  SKIPPED — profile failed integrity check")
                continue

            print(f"\n  [Init: framework]")
            test_init_framework(profile_path, exp_name)

            print(f"\n  [Init: rlog]")
            test_init_rlog(profile_path, exp_name)

            print(f"\n  [Init: nan]")
            test_init_nan(profile_path, exp_name)

            print(f"\n  [Final state]")
            test_final_state(profile_path, exp_name)

            print(f"\n  [Cross-mode DEG consistency]")
            test_cross_mode_deg_consistency(profile_path, exp_name)

            print(f"\n  [Perturbed gene]")
            test_perturbed_gene(
                profile_path, exp_name,
                cfg["perturbed"], cfg["perturbation"],
            )

            print(f"\n  [No 'nan' gene name]")
            test_no_nan_gene_name(profile_path, exp_name)

    print(f"\n{'='*70}")
    print(f"  RESULTS: {passed} passed, {failed} failed, {warnings} warnings")
    print(f"{'='*70}")
    return failed == 0


if __name__ == "__main__":
    success = run_all()
    sys.exit(0 if success else 1)
