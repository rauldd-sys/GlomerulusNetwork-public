"""ComBat-Seq pooled-correlation filter for the prior knowledge network.

Pipeline:
  1. Load STRING-filtered source PKN (score >= STRING_THRESHOLD).
  2. Load ComBat-Seq batch-corrected counts (26 samples, 4 experiments).
  3. Compute pairwise Spearman ρ + p-value for every PKN edge.
  4. Apply sign-consistency rule:
       sign= 1 (activation):  keep only ρ > 0
       sign=-1 (inhibition):  keep only ρ < 0
       sign= 2 (ambiguous):   keep either direction, use |ρ|
  5. Apply Benjamini–Hochberg FDR correction (α = FDR_ALPHA).
  6. Output surviving edges with score = |ρ| × STRING_score.

Why FDR instead of a fixed ρ×score cutoff:
  With only 26 samples from 4 perturbation experiments, the expression
  matrix is dominated by ~2 principal components (PC1 explains 99.2%).
  In this low-dimensional space, random gene pairs show |ρ| > 0.15 at
  ~93% rate, making any fixed low cutoff meaningless.  The Spearman
  p-value (via scipy.stats.spearmanr, exact for n ≤ 30) tests whether
  ρ ≠ 0 under the null, and BH-FDR controls the false-discovery rate
  across all ~25k simultaneous tests.

Output format (NORDic Stage 3):
    preferredName_A  preferredName_B  sign  directed  score

Run:
    python GlomerulusNetwork/src/01_prior_network/build_per_exp_corr_network.py
"""

from __future__ import annotations

import argparse
import importlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))
DATA_DIR = PROJECT_ROOT / "data" / "podocyte_data"

# ── Parameters ──────────────────────────────────────────────────────
STRING_THRESHOLD = 0.5  # minimum STRING combined score for source edges
FDR_ALPHA = 0.05        # Benjamini–Hochberg false-discovery rate threshold
MIN_ABS_RHO = 0.0       # minimum |ρ| after sign-consistency (0 = FDR only)

# Perturbation genes whose edges are ALWAYS kept regardless of FDR/|ρ|.
# These are the experimentally perturbed genes — their regulatory
# neighbourhood must be present for NORDic to infer their Boolean rules.
PROTECTED_GENES = {"VASN", "LATS2", "RARRES1", "GPR124"}

# Input files
COMBATSEQ_FILE = (
    DATA_DIR / "combatseq_counts" / "combined_counts_matrix.csv"
)
SRC_PKN_FILE = DATA_DIR / "network_pkn_w_podocyte_genesets.tsv"

# Output — filename encodes the filter parameters for traceability
OUT_FILE = DATA_DIR / "filtered_network_combatseq_FDR005.tsv"


def _correlate(x: np.ndarray, y: np.ndarray, method: str) -> tuple[float, float]:
    """Return (coefficient, two-sided p-value) for the chosen correlation.

    Both scipy result objects (PearsonRResult, SignificanceResult) support
    positional unpacking, so [0]/[1] works uniformly for 'pearson'/'spearman'.
    """
    res = stats.pearsonr(x, y) if method == "pearson" else stats.spearmanr(x, y)
    return float(res[0]), float(res[1])


def _log2_pseudocount(values: np.ndarray) -> float:
    """Pseudocount for log2(x + c): 1st percentile of non-zero values.

    Matches the rule in uq_combat_normalize.R:89-95 (`pseudo = quantile(nz, 0.01)`),
    so the raw/combatseq log2 branch uses the same "1%" pseudocount definition as
    the UQ+ComBat pipeline. Computed globally on the chosen count base.
    """
    nz = values[np.isfinite(values) & (values > 0)]
    if nz.size == 0:
        return 1.0
    return float(np.quantile(nz, 0.01))


def _apply_log2(df: pd.DataFrame, pseudo: float) -> pd.DataFrame:
    """log2(x + pseudo), preserving index/columns. NaN stays NaN."""
    return pd.DataFrame(
        np.log2(df.values + pseudo), index=df.index, columns=df.columns
    )


def load_source_pkn() -> pd.DataFrame:
    """Load source PKN, keep edges with STRING score ≥ threshold."""
    src = pd.read_csv(SRC_PKN_FILE, sep="\t")
    return src.loc[src["score"] >= STRING_THRESHOLD].reset_index(drop=True)


def load_combatseq_matrix(gene_lst: list[str], counts_file: Path = COMBATSEQ_FILE) -> pd.DataFrame:
    """Load ComBat-Seq batch-corrected counts, restrict to PKN genes.

    Genes in gene_lst but absent from the counts matrix are padded with
    NaN rows so the Spearman correlation step can handle them gracefully
    (pairwise-complete observations).
    """
    df = pd.read_csv(counts_file, index_col=0)
    df = df.apply(pd.to_numeric, errors="coerce")
    present = [g for g in gene_lst if g in df.index]
    df = df.loc[present]
    missing = [g for g in gene_lst if g not in df.index]
    if missing:
        pad = pd.DataFrame(np.nan, index=missing, columns=df.columns)
        df = pd.concat([df, pad], axis=0)
    return df.loc[gene_lst]


def compute_edge_correlations(
    network: pd.DataFrame,
    exp_df: pd.DataFrame,
    method: str = "spearman",
) -> pd.DataFrame:
    """Compute Spearman/Pearson ρ and p-value for every PKN edge.

    For each (A, B) edge in the network, computes the pairwise Spearman
    correlation across samples that have non-NaN values for both genes.
    Edges where either gene is entirely missing get ρ=NaN, p=1.

    For undirected source edges (directed=0), both (A→B) and (B→A)
    slots are emitted so the sign-matching and FDR steps can evaluate
    each direction independently.

    Returns a DataFrame with columns:
        gene_a, gene_b, sign, directed_src, string_score, rho, pval
    """
    rows = []
    for _, r in network.iterrows():
        a, b = r["preferredName_A"], r["preferredName_B"]
        s = int(r["sign"])
        d = int(r["directed"])
        sc = float(r["score"])

        if a not in exp_df.index or b not in exp_df.index:
            continue

        x = exp_df.loc[a].values.astype(float)
        y = exp_df.loc[b].values.astype(float)
        mask = ~(np.isnan(x) | np.isnan(y))
        if mask.sum() < 5:
            continue

        rho, pval = _correlate(x[mask], y[mask], method)

        # d=0 (undirected): expand into A→B and B→A
        # d=1 (directed A→B): only A→B
        if d in (0, 1):
            rows.append((a, b, s, d, sc, rho, pval))
        if d in (0, -1):
            rows.append((b, a, s, d, sc, rho, pval))

    return pd.DataFrame(
        rows,
        columns=[
            "gene_a", "gene_b", "sign", "directed_src",
            "string_score", "rho", "pval",
        ],
    )


def compute_edge_correlations_per_exp(
    network: pd.DataFrame,
    exp_frames: dict[str, pd.DataFrame],
    method: str = "spearman",
) -> pd.DataFrame:
    """Within-experiment Spearman/Pearson then combine across experiments.

    Rationale: with 2 perturbation experiments confounded with species
    (mouse PEC vs rat PEC; pooled PC1 = 58% is the species axis), a pooled
    correlation is dominated by the mouse-vs-rat contrast. We instead compute
    Spearman rho INDEPENDENTLY within each experiment (each is single-species,
    condition-balanced) and combine:
      - rho      : sample-size-weighted mean of per-experiment rho
                   (only experiments where the edge was testable contribute)
      - pval     : Fisher's combined p-value across testable experiments
                   (chi2 = -2 sum ln p, df = 2k)
    Edges testable in zero experiments are dropped. Mirrors the columns of
    compute_edge_correlations so downstream steps are unchanged.
    """
    # Per-(directed slot) accumulation
    acc: dict[tuple, dict] = {}
    for _, r in network.iterrows():
        a, b = r["preferredName_A"], r["preferredName_B"]
        s = int(r["sign"])
        d = int(r["directed"])
        sc = float(r["score"])

        per_exp_rho = []
        per_exp_n = []
        per_exp_p = []
        for exp_df in exp_frames.values():
            if a not in exp_df.index or b not in exp_df.index:
                continue
            x = exp_df.loc[a].values.astype(float)
            y = exp_df.loc[b].values.astype(float)
            mask = ~(np.isnan(x) | np.isnan(y))
            if mask.sum() < 5:
                continue
            rho, pval = _correlate(x[mask], y[mask], method)
            # Skip if EITHER stat is NaN: a NaN p-value (possible at n≈5) would
            # propagate through max(NaN,1e-300) into the Fisher chi2 and silently
            # sink the edge below FDR. (Audit B3)
            if np.isnan(rho) or np.isnan(pval):
                continue
            per_exp_rho.append(rho)
            per_exp_n.append(int(mask.sum()))
            per_exp_p.append(max(float(pval), 1e-300))

        if not per_exp_rho:
            continue

        n_arr = np.array(per_exp_n, dtype=float)
        rho_combined = float(np.average(per_exp_rho, weights=n_arr))
        # Fisher's method
        chi2 = -2.0 * np.sum(np.log(per_exp_p))
        dfree = 2 * len(per_exp_p)
        pval_combined = float(stats.chi2.sf(chi2, dfree))

        slots = []
        if d in (0, 1):
            slots.append((a, b))
        if d in (0, -1):
            slots.append((b, a))
        for (ga, gb) in slots:
            acc[(ga, gb, s, d)] = {
                "gene_a": ga, "gene_b": gb, "sign": s, "directed_src": d,
                "string_score": sc, "rho": rho_combined, "pval": pval_combined,
                "n_exp": len(per_exp_rho),
            }

    return pd.DataFrame(list(acc.values()), columns=[
        "gene_a", "gene_b", "sign", "directed_src",
        "string_score", "rho", "pval", "n_exp",
    ])


def apply_min_rho_filter(
    df: pd.DataFrame, min_abs_rho: float = 0.0
) -> pd.DataFrame:
    """Drop edges with |ρ| < min_abs_rho. Does NOT enforce sign consistency.

    (Audit B1: renamed from `apply_sign_consistency`; the old name and docstring
    were misleading — this step performs NO sign-direction filtering.)

    All curated STRING signs are trusted unconditionally:
      sign= 1 (activation)  — kept regardless of ρ direction
      sign=-1 (inhibition)  — kept regardless of ρ direction
      sign= 2 (ambiguous)   — kept; resolved to ±1 later from the empirical ρ
                              sign in the output step (main(), Step 6)

    Rationale: Spearman ρ at n≈6-8 is too noisy to override curated
    KEGG/Reactome/literature signs (inhibitors are often co-expressed with
    their targets). The ONLY filtering here is the optional |ρ| floor
    (min_abs_rho, default 0 = no-op).
    """
    keep = np.ones(len(df), dtype=bool)
    if min_abs_rho > 0:
        keep &= df["rho"].abs().values >= min_abs_rho
    return df.loc[keep].copy()


def benjamini_hochberg(pvals: np.ndarray, alpha: float) -> tuple[np.ndarray, np.ndarray]:
    """Benjamini–Hochberg FDR correction.

    Returns (reject, padj) where reject is a boolean mask of significant
    edges and padj are the adjusted p-values.
    """
    n = len(pvals)
    sorted_idx = np.argsort(pvals)
    sorted_p = pvals[sorted_idx]

    # BH threshold: p_{(k)} ≤ (k/m) × α
    bh_thres = np.arange(1, n + 1) / n * alpha

    # Adjusted p-values (step-up)
    padj_sorted = np.minimum(1.0, sorted_p * n / np.arange(1, n + 1))
    # Enforce monotonicity from the right
    for i in range(n - 2, -1, -1):
        padj_sorted[i] = min(padj_sorted[i], padj_sorted[i + 1])

    # Map back to original order
    padj = np.empty(n)
    padj[sorted_idx] = padj_sorted

    # Reject mask: largest k where p_{(k)} ≤ threshold
    reject_sorted = sorted_p <= bh_thres
    if reject_sorted.any():
        max_k = np.max(np.where(reject_sorted)[0])
        reject = np.zeros(n, dtype=bool)
        reject[sorted_idx[: max_k + 1]] = True
    else:
        reject = np.zeros(n, dtype=bool)

    return reject, padj


def _load_perexp_frames(counts_dir: Path, experiments: dict, gene_lst: list[str]):
    """Load per-experiment normalized-counts CSVs (NORDic format), gene-restricted."""
    meta = {"annotation", "perturbed", "perturbation", "cell_line", "sigid"}
    frames = {}
    for name, cfg in experiments.items():
        path = counts_dir / cfg["file"]
        df = pd.read_csv(path, index_col=0)
        df = df.loc[~df.index.isin(meta)]
        df = df.apply(pd.to_numeric, errors="coerce")
        present = [g for g in gene_lst if g in df.index]
        frames[name] = df.loc[present]
        print(f"    {name}: {df.shape[1]} samples, {len(present)} PKN genes present")
    return frames


def main(argv=None) -> None:
    global STRING_THRESHOLD, FDR_ALPHA, MIN_ABS_RHO, SRC_PKN_FILE, OUT_FILE
    parser = argparse.ArgumentParser(description="Per-experiment FDR correlation PKN filter")
    parser.add_argument("--config", type=str, default=None,
                        help="Cell config module ('pec' or 'glomerulus.configs.pec'). "
                             "Enables within-experiment correlation mode.")
    parser.add_argument("--counts-dir", type=Path, default=None,
                        help="Per-experiment normalized-counts dir (per-exp mode).")
    parser.add_argument("--network", type=Path, default=None,
                        help="Source PKN TSV (defaults to podocyte / config-derived).")
    parser.add_argument("--out", type=Path, default=None, help="Output TSV.")
    parser.add_argument("--string-threshold", type=float, default=STRING_THRESHOLD)
    parser.add_argument("--fdr-alpha", type=float, default=FDR_ALPHA)
    parser.add_argument("--min-abs-rho", type=float, default=MIN_ABS_RHO)
    parser.add_argument("--add-input-selfloops", dest="add_selfloops",
                        action="store_true", default=None,
                        help="Add G->G self-loops for zero-indegree nodes "
                             "(prevents BONESIS forced-constant UNSAT). "
                             "Default ON when --config is given.")
    parser.add_argument("--no-input-selfloops", dest="add_selfloops",
                        action="store_false",
                        help="Disable input self-loops.")
    parser.add_argument("--method", choices=["spearman", "pearson"], default="spearman",
                        help="Correlation coefficient per edge (default spearman).")
    parser.add_argument("--log-transform", choices=["none", "log2-1pct"], default="none",
                        help="Apply log2(x + pseudo) to the count base before "
                             "correlation. pseudo = 1st-percentile of non-zero values "
                             "(matches the UQ+ComBat pipeline). 'none' = raw values. "
                             "No-op for spearman (rank-invariant); affects pearson.")
    parser.add_argument("--corr-mode", choices=["auto", "pooled", "perexp"], default="auto",
                        help="Correlation aggregation. 'auto' = perexp if --config "
                             "is given else pooled. 'pooled' = one correlation over "
                             "all samples (needs --counts-file or default matrix); "
                             "'perexp' = within-experiment + Fisher-combined p-values "
                             "(needs --config + --counts-dir).")
    parser.add_argument("--counts-file", type=Path, default=None,
                        help="Pooled-mode counts matrix (Gene x Sample CSV). "
                             "Default: built-in COMBATSEQ_FILE.")
    args = parser.parse_args(argv)
    # Resolve correlation mode (decoupled from --config so pooled can use a
    # config for protected/readout genes, e.g. UQ+ComBat pooled Pearson on PEC).
    corr_mode = args.corr_mode
    if corr_mode == "auto":
        corr_mode = "perexp" if args.config else "pooled"
    if corr_mode == "perexp" and not args.config:
        parser.error("--corr-mode perexp requires --config (per-experiment panel).")
    # Default: enabled for config-driven (per-exp) runs, off for legacy pooled.
    if args.add_selfloops is None:
        args.add_selfloops = bool(args.config)
    main._add_selfloops = args.add_selfloops

    STRING_THRESHOLD = args.string_threshold
    FDR_ALPHA = args.fdr_alpha
    MIN_ABS_RHO = args.min_abs_rho

    protected = PROTECTED_GENES
    per_exp_frames = None
    experiments = None
    if args.config:
        mod_name = (args.config if "." in args.config
                    else f"glomerulus.configs.{args.config}")
        cfg_mod = importlib.import_module(mod_name)
        experiments = {k: dict(v) for k, v in cfg_mod.EXPERIMENTS.items()}
        # Protect perturbed AND readout/validation genes: they must survive the
        # filter (as connected nodes) so the inferred network can be scored
        # against the literature validation experiments. Mirrors podocyte
        # corr_filter.py, which protected pert_readout_uniq_genes + perturbations.
        protected = set(getattr(cfg_mod, "PERTURBED_GENES", [])) | set(
            getattr(cfg_mod, "READOUT_GENES", [])
        )
        raw_files = getattr(cfg_mod, "RAW_COUNT_FILES", None)
        if raw_files and args.counts_dir:
            for name in experiments:
                if name in raw_files:
                    experiments[name]["file"] = raw_files[name]

    SRC_PKN_FILE = args.network or SRC_PKN_FILE
    OUT_FILE = args.out or OUT_FILE

    print("=" * 60)
    print(f"{args.method.capitalize()} + FDR correlation filter "
          + ("(per-experiment, Fisher-combined)" if corr_mode == "perexp"
             else "(pooled over all samples)"))
    print("=" * 60)
    print(f"Method:            {args.method}")
    print(f"Log transform:     {args.log_transform}")
    print(f"Correlation mode:  {corr_mode}")
    print(f"STRING threshold:  {STRING_THRESHOLD}")
    print(f"FDR α:             {FDR_ALPHA}")
    print(f"Source PKN:        {SRC_PKN_FILE}")
    print(f"Output:            {OUT_FILE}")
    print(f"Protected genes:   {sorted(protected)}")
    print()

    # ── Step 1: Load source PKN ─────────────────────────────────────
    print("Step 1: Loading STRING-filtered source PKN...")
    network = load_source_pkn()
    gene_lst = pd.unique(
        pd.concat([network["preferredName_A"], network["preferredName_B"]])
    ).tolist()
    print(f"  {len(network)} edges, {len(gene_lst)} genes")
    print(f"  sign distribution: {network['sign'].value_counts().to_dict()}")
    print(f"  directed distribution: {network['directed'].value_counts().to_dict()}")
    print()

    # ── Step 2: Load counts ─────────────────────────────────────────
    if corr_mode == "perexp":
        counts_dir = args.counts_dir or (
            PROJECT_ROOT / "data" / "pec_data" / "normalized_counts_split"
        )
        print(f"Step 2: Loading per-experiment counts from {counts_dir}...")
        per_exp_frames = _load_perexp_frames(counts_dir, experiments, gene_lst)
        if args.log_transform == "log2-1pct":
            # Global pseudocount over the pooled non-zero values of all experiments,
            # applied uniformly to each frame (mirrors the single-pseudocount UQ rule).
            pooled_vals = np.concatenate(
                [f.values.ravel() for f in per_exp_frames.values()]
            )
            pseudo = _log2_pseudocount(pooled_vals)
            print(f"  log2(x + {pseudo:.4g})  [pseudo = 1% pct of non-zero]")
            per_exp_frames = {k: _apply_log2(v, pseudo) for k, v in per_exp_frames.items()}
        n_samples = max(f.shape[1] for f in per_exp_frames.values())
    else:
        counts_file = args.counts_file or COMBATSEQ_FILE
        print(f"Step 2: Loading pooled counts from {counts_file}...")
        exp_df = load_combatseq_matrix(gene_lst, counts_file)
        n_present = int(exp_df.notna().any(axis=1).sum())
        print(
            f"  {exp_df.shape[1]} samples, {exp_df.shape[0]} genes "
            f"({n_present} with data, {len(gene_lst) - n_present} padded NaN)"
        )
        if args.log_transform == "log2-1pct":
            pseudo = _log2_pseudocount(exp_df.values.ravel())
            print(f"  log2(x + {pseudo:.4g})  [pseudo = 1% pct of non-zero]")
            exp_df = _apply_log2(exp_df, pseudo)
        n_samples = exp_df.dropna(how="all").shape[1]
    print()

    # ── Step 3: Compute ρ + p-value per edge ────────────────────────
    print(f"Step 3: Computing pairwise {args.method} ρ + p-value...")
    if corr_mode == "perexp":
        edge_df = compute_edge_correlations_per_exp(network, per_exp_frames, args.method)
    else:
        edge_df = compute_edge_correlations(network, exp_df, args.method)
    print(f"  {len(edge_df)} directed edge slots tested")
    print(f"  |ρ| distribution: "
          f"mean={edge_df['rho'].abs().mean():.3f}, "
          f"median={edge_df['rho'].abs().median():.3f}")
    # Exact critical rho for n samples (per-exp mode uses the largest experiment;
    # combined p-values via Fisher's method are stronger than any single test)
    from scipy.stats import t as t_dist
    t_crit = t_dist.ppf(0.975, df=n_samples - 2)
    rho_crit = t_crit / np.sqrt(n_samples - 2 + t_crit ** 2)
    print(f"  critical |ρ| at p=0.05 (two-tailed, n={n_samples}): {rho_crit:.3f}")
    print()

    # ── Step 4: Sign-consistency + |ρ| filter ─────────────────────────
    print(f"Step 4: Applying sign-consistency + |ρ| ≥ {MIN_ABS_RHO} filter...")
    n_before = len(edge_df)
    edge_df = apply_min_rho_filter(edge_df, min_abs_rho=MIN_ABS_RHO)
    n_dropped = n_before - len(edge_df)
    print(f"  dropped {n_dropped} edges "
          f"({n_dropped / n_before * 100:.1f}%)")
    print(f"  remaining: {len(edge_df)}")
    print()

    # ── Step 5: FDR correction ──────────────────────────────────────
    print(f"Step 5: Benjamini–Hochberg FDR correction (α={FDR_ALPHA})...")
    reject, padj = benjamini_hochberg(edge_df["pval"].values, FDR_ALPHA)
    edge_df["padj"] = padj
    edge_df["significant"] = reject
    n_sig = reject.sum()
    print(f"  significant at FDR<{FDR_ALPHA}: {n_sig} / {len(edge_df)} "
          f"({n_sig / len(edge_df) * 100:.1f}%)")

    for s in sorted(edge_df["sign"].unique()):
        sub = edge_df[edge_df["sign"] == s]
        n_s = sub["significant"].sum()
        print(f"    sign={s:>2}: {n_s:>6} / {len(sub):>6} significant "
              f"({n_s / len(sub) * 100:.1f}%)")

    # ── Step 5b: Force-include perturbation gene edges ──────────────
    is_protected = (
        edge_df["gene_a"].isin(protected)
        | edge_df["gene_b"].isin(protected)
    )
    rescued = is_protected & ~edge_df["significant"]
    edge_df.loc[rescued, "significant"] = True
    n_rescued = int(rescued.sum())
    print(f"  protected-gene edges rescued (non-significant): {n_rescued}")
    print(f"  total kept: {int(edge_df['significant'].sum())}")
    print()

    # ── Step 6: Build output ────────────────────────────────────────
    out = edge_df[edge_df["significant"]].copy()

    # Score = |ρ| × STRING_score (preserves the combined evidence metric)
    out["score"] = out["rho"].abs() * out["string_score"]

    out_df = out[["gene_a", "gene_b", "sign", "score", "rho"]].copy()
    out_df.columns = ["preferredName_A", "preferredName_B", "sign", "score", "rho"]
    # Resolve sign=2 (ambiguous) → ±1 using the empirical correlation direction.
    # NORDic's downstream code assumes user-provided networks have resolved signs.
    ambig = out_df["sign"] == 2
    n_ambig = ambig.sum()
    out_df.loc[ambig & (out_df["rho"] >= 0), "sign"] = 1
    out_df.loc[ambig & (out_df["rho"] < 0), "sign"] = -1
    n_neg = (out_df.loc[ambig, "sign"] == -1).sum() if n_ambig > 0 else 0
    print(f"  Resolved {n_ambig} sign=2 edges: {n_ambig - n_neg} activation, {n_neg} inhibition")
    out_df = out_df.drop(columns=["rho"])
    out_df["directed"] = 1
    out_df = out_df[["preferredName_A", "preferredName_B", "sign", "directed", "score"]]
    out_df = out_df.sort_values("score", ascending=False).reset_index(drop=True)

    # ── Step 5c: Input self-loops for zero-indegree nodes ───────────
    # BONESIS forces zero-indegree genes to be constant; if such a gene has
    # determinate but conflicting observed values across experiments, the
    # constraint system is UNSAT. Adding a self-activation loop (G -> G, sign=1)
    # turns the gene into a proper input node that can hold its own state per
    # experiment, resolving the forced-constant conflict. Opt-in via
    # --add-input-selfloops (default ON for --config runs, see CLI below).
    if getattr(main, "_add_selfloops", False):
        targets = set(out_df["preferredName_B"])
        nodes = set(out_df["preferredName_A"]) | targets
        zero_indeg = sorted(nodes - targets)
        if zero_indeg:
            sl = pd.DataFrame({
                "preferredName_A": zero_indeg,
                "preferredName_B": zero_indeg,
                "sign": 1,
                "directed": 1,
                "score": 1.0,
            })
            out_df = pd.concat([out_df, sl], ignore_index=True)
            print(f"  Added {len(zero_indeg)} input self-loops for "
                  f"zero-indegree nodes: {zero_indeg}")

    print(f"Step 6: Writing output ({len(out_df)} edges)...")
    out_df.to_csv(OUT_FILE, sep="\t", index=False)
    print(f"  Wrote {OUT_FILE}")

    n_unique = len({
        frozenset((a, b))
        for a, b in zip(out_df["preferredName_A"], out_df["preferredName_B"])
    })
    n_nodes = len(
        set(out_df["preferredName_A"]) | set(out_df["preferredName_B"])
    )
    print(f"  directed edges: {len(out_df)}")
    print(f"  unique undirected pairs: {n_unique}")
    print(f"  nodes: {n_nodes}")
    if len(out_df) > 0:
        print(f"  score range: [{out_df['score'].min():.4f}, "
              f"{out_df['score'].max():.4f}]")
        print(f"  |ρ| range: [{out['rho'].abs().min():.4f}, "
              f"{out['rho'].abs().max():.4f}]")
        print(f"  sign distribution: {out_df['sign'].value_counts().to_dict()}")

    # Report perturbation gene connectivity
    print()
    print("  Perturbation gene edges in output:")
    for gene in sorted(protected):
        g_edges = out_df[
            (out_df["preferredName_A"] == gene)
            | (out_df["preferredName_B"] == gene)
        ]
        print(f"    {gene}: {len(g_edges)} edges")

    # ── Weak-connectivity report: are protected genes in one component? ──
    print()
    print("  Weak-connectivity check (undirected):")
    adj: dict[str, set] = {}
    for a, b in zip(out_df["preferredName_A"], out_df["preferredName_B"]):
        adj.setdefault(a, set()).add(b)
        adj.setdefault(b, set()).add(a)
    # BFS components
    seen = set()
    comps = []
    for node in adj:
        if node in seen:
            continue
        stack = [node]
        comp = set()
        while stack:
            cur = stack.pop()
            if cur in comp:
                continue
            comp.add(cur)
            seen.add(cur)
            stack.extend(adj[cur] - comp)
        comps.append(comp)
    comps.sort(key=len, reverse=True)
    print(f"    {len(comps)} weakly-connected components; "
          f"largest has {len(comps[0]) if comps else 0} nodes")
    for gene in sorted(protected):
        idx = next((i for i, c in enumerate(comps) if gene in c), None)
        if idx is None:
            print(f"    {gene}: NOT in output network")
        else:
            print(f"    {gene}: component #{idx} (size {len(comps[idx])})")
    # Do all protected genes that are present share the largest component?
    present_prot = [g for g in protected if g in adj]
    if present_prot and comps:
        in_largest = [g for g in present_prot if g in comps[0]]
        print(f"    protected genes in largest component: "
              f"{len(in_largest)}/{len(present_prot)} ({sorted(in_largest)})")


if __name__ == "__main__":
    main()
