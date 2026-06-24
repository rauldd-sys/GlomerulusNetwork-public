"""End-to-end NORDic inference orchestration.

Single source of truth for the run-time plumbing that previously lived
inline in three places (nordic_runner.py, autonomous_sweep.py, cluster
worker.py):

- ``OutputCapture``      stdout/stderr tee with failure-pattern detection
- ``RunWatchdog``        timeout / memory / grounding-stall killer thread
- ``classify_output``    parse solution.bnet + INFLUENCES_*.csv into a stats dict
- ``build_experiments_csv``  unified NORDic experiments-CSV builder
                         (pooled | per-exp | ComBat | DESeq2-overrides)
- ``run_inference_core`` single end-to-end inference function

All callers must use these. Inline median+0.5→NaN collapsing has been
replaced by :func:`glomerulus.collapse.collapse_signature` (majority
vote with ``min_determinate=2``), which differs from the legacy collapse
on genes that have ≥1 indeterminate replicate — that is intentional.
"""

from __future__ import annotations

import json
import logging
import os
import signal
import sys
import threading
import time
import traceback
import warnings
from datetime import datetime
from pathlib import Path
from typing import Optional, Union

import numpy as np
import pandas as pd

from glomerulus.collapse import collapse_signature
from glomerulus.nordic_format import METADATA_ROWS
from glomerulus.patches import patch_bonesis_hyphens
from glomerulus.sanitize import sanitize_gene_names

# ---------------------------------------------------------------------------
# Logger
# ---------------------------------------------------------------------------
logger = logging.getLogger("glomerulus.orchestration")
if not logger.handlers:
    handler = logging.StreamHandler(sys.stdout)
    handler.setFormatter(
        logging.Formatter("[%(asctime)s] [ORCH] %(message)s", "%H:%M:%S")
    )
    logger.addHandler(handler)
    logger.setLevel(logging.INFO)
    logger.propagate = False


def log(msg: str) -> None:
    logger.info(msg)


# ---------------------------------------------------------------------------
# Failure-pattern detection
# ---------------------------------------------------------------------------
FAILURE_PATTERNS = {
    "NO_SOLUTION": "No solution found",
    "CLASP_OVERFLOW": "Value too large",
    "CLASP_OVERFLOW_ALT": "Id out of range",
}


# ---------------------------------------------------------------------------
# Stdout/stderr capture with failure-pattern detection
# ---------------------------------------------------------------------------
class OutputCapture:
    """Tee stdout/stderr to a log file and watch for failure patterns."""

    def __init__(self, log_path: Path):
        self.log_file = open(log_path, "a")
        self.buffer: list[str] = []
        self.failure_detected: Optional[str] = None
        self._lock = threading.Lock()

    def write(self, data: str) -> None:
        sys.__stdout__.write(data)
        self.log_file.write(data)
        self.log_file.flush()
        with self._lock:
            self.buffer.append(data)
            for code, pattern in FAILURE_PATTERNS.items():
                if pattern in data:
                    self.failure_detected = code

    def flush(self) -> None:
        sys.__stdout__.flush()
        self.log_file.flush()

    def close(self) -> None:
        self.log_file.close()

    def get_full_output(self) -> str:
        with self._lock:
            return "".join(self.buffer)


# ---------------------------------------------------------------------------
# Watchdog: timeout / memory / grounding stall
# ---------------------------------------------------------------------------
class RunWatchdog(threading.Thread):
    """Monitor a running inference and kill it if it exceeds limits."""

    def __init__(
        self,
        pid: int,
        timeout_seconds: float,
        max_memory_gb: float,
        capture: OutputCapture,
        grounding_timeout_min: float = 30.0,
        on_kill=None,
    ):
        super().__init__(daemon=True)
        self.pid = pid
        self.timeout_seconds = timeout_seconds
        self.max_memory_bytes = max_memory_gb * 1024**3
        self.capture = capture
        self.grounding_timeout_min = grounding_timeout_min
        self.start_time = time.time()
        self.grounding_start: Optional[float] = None
        self.stop_event = threading.Event()
        self.kill_reason: Optional[str] = None
        # Called (from this watchdog thread) with the kill reason just BEFORE we
        # SIGTERM the main process. Because os.kill(SIGTERM) on a process with no
        # handler terminates it immediately — before the main thread can write its
        # result JSON, and a Python signal handler can't preempt clingo C-grounding
        # anyway — we let the watchdog thread persist the outcome itself. (Audit B6.)
        self.on_kill = on_kill

    def _fire(self, reason: str) -> None:
        """Record the kill reason, persist the outcome, then SIGTERM the process."""
        self.kill_reason = reason
        if self.on_kill is not None:
            try:
                self.on_kill(reason)
            except Exception:  # never let bookkeeping block the kill
                pass
        os.kill(self.pid, signal.SIGTERM)

    def run(self) -> None:
        import psutil

        try:
            proc = psutil.Process(self.pid)
        except psutil.NoSuchProcess:
            return

        while not self.stop_event.is_set():
            elapsed = time.time() - self.start_time

            if elapsed > self.timeout_seconds:
                log(f"TIMEOUT after {elapsed / 3600:.1f}h - killing process")
                self._fire("TIMEOUT")
                return

            try:
                # Count the whole process tree: NORDic/clingo grounding can run in
                # child processes whose RSS the parent doesn't report, so a
                # main-process-only check would miss real OOMs (Audit B7).
                mem = proc.memory_info().rss
                for ch in proc.children(recursive=True):
                    try:
                        mem += ch.memory_info().rss
                    except (psutil.NoSuchProcess, psutil.AccessDenied):
                        pass
                if mem > self.max_memory_bytes:
                    log(
                        f"MEMORY_EXCEEDED ({mem / 1024**3:.1f}GB incl. children) "
                        f"- killing process"
                    )
                    self._fire("MEMORY_EXCEEDED")
                    return
            except (psutil.NoSuchProcess, psutil.AccessDenied):
                pass

            if self.capture.failure_detected:
                self.kill_reason = self.capture.failure_detected
                return  # let the process exit naturally (no kill -> normal write)

            output_text = self.capture.get_full_output()
            if "Grounding..." in output_text and self.grounding_start is None:
                self.grounding_start = time.time()
            if self.grounding_start and "done in" not in output_text:
                g_elapsed = (time.time() - self.grounding_start) / 60.0
                if g_elapsed > self.grounding_timeout_min:
                    log(
                        f"GROUNDING_TIMEOUT after {g_elapsed:.0f}min - killing"
                    )
                    self._fire("GROUNDING_TIMEOUT")
                    return

            self.stop_event.wait(5)

    def stop(self) -> None:
        self.stop_event.set()


# ---------------------------------------------------------------------------
# Output classification
# ---------------------------------------------------------------------------
def classify_output(output_dir: Path, string_score: float) -> dict:
    """Examine solver output files and classify the result.

    ``string_score`` is accepted for forward-compatibility with output
    paths that incorporate it but is not used by the current heuristic.
    """
    import glob

    result = {
        "has_solution": False,
        "nodes": 0,
        "edges": 0,
        "positive_edges": 0,
        "negative_edges": 0,
        "nontrivial_functions": 0,
        "is_degenerate": True,
    }

    bnet = Path(output_dir) / "solution.bnet"
    if bnet.exists():
        result["has_solution"] = True
        lines = bnet.read_text().strip().split("\n")
        result["nodes"] = len(lines)
        trivial = sum(1 for line in lines if line.strip().endswith(", 1") or line.strip().endswith(", 0"))
        result["nontrivial_functions"] = len(lines) - trivial

    inf_files = sorted(glob.glob(str(Path(output_dir) / "INFLUENCES_*.csv")))
    if inf_files:
        inf_df = pd.read_csv(inf_files[0], index_col=0)
        result["nodes"] = inf_df.shape[0]
        result["edges"] = int((inf_df != 0).sum().sum())
        result["positive_edges"] = int((inf_df > 0).sum().sum())
        result["negative_edges"] = int((inf_df < 0).sum().sum())
        # These edge counts come from the prior-PKN INFLUENCES matrix (written
        # before model selection), NOT the inferred solution. The per-solution
        # edge count is logged by recover_worker as `edges=…`. (Audit B8/D2.)
        result["edges_source"] = "prior_PKN"

    if result["negative_edges"] > 10 and result.get("nontrivial_functions", 0) > 20:
        result["is_degenerate"] = False

    return result


# ---------------------------------------------------------------------------
# NORDic experiments-CSV builder
# ---------------------------------------------------------------------------
def _make_column(
    csv_name: str,
    cell_line: str,
    genes: pd.Series,
    *,
    annotation: str,
    perturbed: str = "None",
    perturbation: str = "None",
) -> dict:
    return {
        "csv_name": csv_name,
        "meta": {
            "annotation": annotation,
            "perturbed": perturbed,
            "perturbation": perturbation,
            "cell_line": cell_line,
            "sigid": csv_name,
        },
        "genes": genes,
    }


def _load_exp_matrix(
    exp_name: str, cfg: dict, counts_dir: Path
) -> tuple[pd.DataFrame, list[str], list[str]]:
    expr_path = Path(counts_dir) / cfg["file"]
    if not expr_path.exists():
        raise FileNotFoundError(f"Missing counts file: {expr_path}")
    df = pd.read_csv(expr_path, index_col=0).apply(pd.to_numeric, errors="coerce")
    df = df.drop(index=[r for r in METADATA_ROWS if r in df.index])
    n_ctrl = cfg["n_control"]
    ncols = df.shape[1]
    cfg_ctrl, cfg_treat = cfg.get("controls"), cfg.get("treated")

    # Preferred (Audit B13): identify control/treated columns BY NAME from the
    # config, which is order-independent. Verified to equal the positional split
    # for all podocyte + PEC experiments, but unlike positional it can't be
    # silently broken by a reordered CSV, and it validates the columns exist.
    if cfg_ctrl and cfg_treat:
        if len(cfg_ctrl) != n_ctrl:
            raise ValueError(
                f"{exp_name}: config inconsistency — n_control={n_ctrl} but "
                f"len(controls)={len(cfg_ctrl)}"
            )
        missing = [c for c in list(cfg_ctrl) + list(cfg_treat) if c not in df.columns]
        if missing:
            raise ValueError(
                f"{exp_name}: config control/treated columns absent from "
                f"{expr_path}: {missing}. Columns present: {list(df.columns)}"
            )
        return df, list(cfg_ctrl), list(cfg_treat)

    # Fallback: positional, controls-first (configs without explicit controls/
    # treated lists, e.g. glomerulus). Guard against a nonsensical n_control.
    if not (0 < n_ctrl < ncols):
        raise ValueError(
            f"{exp_name}: n_control={n_ctrl} invalid for {ncols} sample columns "
            f"{list(df.columns)} (need 0 < n_control < n_samples, controls first)"
        )
    return df, list(df.columns[:n_ctrl]), list(df.columns[n_ctrl:])


def _binarize_one(df: pd.DataFrame, threshold: float) -> pd.DataFrame:
    from NORDic.UTILS.utils_state import binarize_experiments  # noqa: E402

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return binarize_experiments(df.astype(float), thres=threshold, njobs=1)


def _filter_low_expression(
    df: pd.DataFrame,
    min_mean_count: float,
) -> pd.DataFrame:
    """Independent filtering: drop genes below a mean-count threshold.

    Analogous to DESeq2's independent filtering (Ignatiadis et al. 2016).
    Low-expression genes have dropout zeros that create false determinate
    calls in NORDic's qnorm → min-max → threshold binarization.  Filtering
    by mean counts (independent of the binarization statistic) removes them
    without inflating false positives.

    Use :func:`find_independent_filter_threshold` to compute the optimal
    threshold per experiment (L-method knee detection).
    """
    if min_mean_count < 0:
        return df
    if min_mean_count == 0:
        # allzero mode: only remove genes with zero counts in ALL samples
        keep = df.sum(axis=1) > 0
        n_dropped = (~keep).sum()
        if n_dropped:
            log(f"    Dropped {n_dropped} all-zero genes ({keep.sum()} remaining)")
        return df.loc[keep]
    mean_counts = df.mean(axis=1)
    keep = mean_counts >= min_mean_count
    n_dropped = (~keep).sum()
    if n_dropped:
        log(
            f"    Independent filter (mean >= {min_mean_count}): "
            f"dropped {n_dropped} genes ({keep.sum()} remaining)"
        )
    return df.loc[keep]


def find_independent_filter_threshold(
    df: pd.DataFrame,
    ctrl_cols: list[str],
    treat_cols: list[str],
    ref_bin_threshold: float = 0.10,
    candidate_thresholds: list[float] | None = None,
) -> float:
    """Find the optimal mean-count filter threshold via L-method knee detection.

    Sweeps candidate thresholds, binarizes at ``ref_bin_threshold``, counts
    treated determinates after collapse, then finds the knee (transition
    from noise removal to signal loss) using two-line regression.

    The result is stable across binarization thresholds and experiments
    (typically 1.0–2.5).
    """
    import numpy as np
    from glomerulus.collapse import collapse_signature as _cs

    warnings.warn(
        "find_independent_filter_threshold (L-method knee filter) is DEPRECATED "
        "and methodologically rejected (drops podocyte markers e.g. NPHS2/TRPC6; "
        "Bourgon independent-filtering assumptions do not hold here). The sweeps "
        "use min_mean_count=0.0 (allzero); this is only reachable via "
        "min_mean_count='auto'. (Audit B9)",
        DeprecationWarning, stacklevel=2,
    )
    log("  WARNING: DEPRECATED knee-filter active (min_mean_count='auto') — "
        "methodologically rejected; prefer allzero (0.0)")

    if candidate_thresholds is None:
        candidate_thresholds = list(np.arange(0, 15, 0.5))

    mean_counts = df.mean(axis=1)
    degs: list[int] = []
    for t in candidate_thresholds:
        filt = df.loc[mean_counts >= t] if t > 0 else df.loc[df.sum(axis=1) > 0]
        if filt.empty:
            degs.append(0)
            continue
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            binary = _binarize_one(filt, ref_bin_threshold)
        treat_sig = _cs(binary, treat_cols)
        degs.append(int(treat_sig.notna().sum()))

    ft_arr = np.array(candidate_thresholds, dtype=float)
    deg_arr = np.array(degs, dtype=float)

    # L-method: find split point minimising total weighted MSE of two lines
    best_mse = float("inf")
    best_t = candidate_thresholds[0]
    for i in range(3, len(ft_arr) - 3):
        x1, y1 = ft_arr[: i + 1], deg_arr[: i + 1]
        x2, y2 = ft_arr[i:], deg_arr[i:]
        p1 = np.polyfit(x1, y1, 1)
        p2 = np.polyfit(x2, y2, 1)
        mse = (
            np.mean((np.polyval(p1, x1) - y1) ** 2) * len(x1)
            + np.mean((np.polyval(p2, x2) - y2) ** 2) * len(x2)
        )
        if mse < best_mse:
            best_mse = mse
            best_t = float(ft_arr[i])

    log(f"    Independent filter knee: mean >= {best_t}")
    return best_t


def _resolve_min_mean_count(
    raw_value,
    exp_name: str,
    df: pd.DataFrame,
    ctrl_cols: list[str],
    treat_cols: list[str],
) -> float:
    """Resolve the min_mean_count parameter for a single experiment.

    Accepts:
      None          → no filtering (return -1 sentinel)
      "allzero"     → return 0 (all-zero filter only)
      0 / 0.0       → return 0 (all-zero filter only)
      float > 0     → use that threshold directly
      dict          → look up exp_name key
      "auto"        → compute via L-method
    """
    if raw_value is None:
        return -1.0
    if isinstance(raw_value, str):
        if raw_value == "allzero":
            return 0.0
        if raw_value == "auto":
            return find_independent_filter_threshold(
                df, ctrl_cols, treat_cols
            )
        try:
            return float(raw_value)
        except ValueError:
            raise ValueError(f"Unknown min_mean_count value: {raw_value!r}")
    if isinstance(raw_value, dict):
        v = raw_value.get(exp_name)
        if v is None:
            return 0.0
        return float(v)
    return float(raw_value)


def _binarize_per_exp(
    nordic_exps: dict, counts_dir: Path, thresholds: dict,
    min_mean_count=0.0,
) -> tuple[pd.DataFrame, dict]:
    """Binarize each experiment in isolation; merge to one wide frame."""
    frames = []
    column_map: dict = {}
    for exp_name, cfg in nordic_exps.items():
        log(f"  Binarizing {exp_name} per-exp at thres={thresholds[exp_name]}")
        df, ctrl, treated = _load_exp_matrix(exp_name, cfg, counts_dir)
        threshold = _resolve_min_mean_count(
            min_mean_count, exp_name, df, ctrl, treated
        )
        if threshold >= 0:
            df = _filter_low_expression(df, threshold)
        binary = _binarize_one(df, thresholds[exp_name])
        frames.append(binary)
        column_map[exp_name] = {"ctrl": ctrl, "treated": treated, "cfg": cfg}
    binary_all = pd.concat(frames, axis=1, join="outer")
    return binary_all, column_map


def _binarize_pooled(
    nordic_exps: dict, counts_dir: Path, thresholds: dict,
    min_mean_count=0.0,
) -> tuple[pd.DataFrame, dict]:
    """Concatenate all experiments' samples then binarize once jointly.

    All experiments share a single threshold (cluster-worker semantics);
    if ``thresholds`` carries different values per experiment we error
    rather than picking arbitrarily.
    """
    unique_thres = set(thresholds.values())
    if len(unique_thres) != 1:
        raise ValueError(
            f"mode='pooled' requires a single threshold, got {thresholds}"
        )
    bin_thres = next(iter(unique_thres))

    frames = []
    column_map: dict = {}
    for exp_name, cfg in nordic_exps.items():
        df, ctrl, treated = _load_exp_matrix(exp_name, cfg, counts_dir)
        mmc_threshold = _resolve_min_mean_count(
            min_mean_count, exp_name, df, ctrl, treated
        )
        if mmc_threshold >= 0:
            df = _filter_low_expression(df, mmc_threshold)
        new_ctrl = [f"{exp_name}__{c}" for c in ctrl]
        new_treated = [f"{exp_name}__{c}" for c in treated]
        df.columns = new_ctrl + new_treated
        column_map[exp_name] = {"ctrl": new_ctrl, "treated": new_treated, "cfg": cfg}
        frames.append(df)
    # Outer join: genes absent from an experiment stay NaN (not zero).
    # qnorm skips NaN positions, so experiment-specific genes are binarized
    # only in the experiments where they were actually measured.
    pooled = pd.concat(frames, axis=1, join="outer")
    log(
        f"  Pooled matrix: {pooled.shape[0]} genes x {pooled.shape[1]} samples, "
        f"thres={bin_thres}"
    )
    binary = _binarize_one(pooled, bin_thres)
    return binary, column_map


def _binarize_combat(
    nordic_exps: dict,
    combat_path: Path,
    thresholds: dict,
    min_mean_count=0.0,
) -> tuple[pd.DataFrame, dict]:
    """Read a ComBat-corrected counts matrix and binarize once."""
    unique_thres = set(thresholds.values())
    if len(unique_thres) != 1:
        raise ValueError(
            f"mode='combat' requires a single threshold, got {thresholds}"
        )
    threshold = next(iter(unique_thres))
    if combat_path is None or not Path(combat_path).exists():
        raise FileNotFoundError(f"ComBat matrix missing: {combat_path}")

    combat = pd.read_csv(combat_path, index_col=0).apply(
        pd.to_numeric, errors="coerce"
    )
    mmc = float(min_mean_count) if not isinstance(min_mean_count, (dict, str)) else 0.0
    if mmc >= 0:
        combat = _filter_low_expression(combat, mmc)
    log(f"  ComBat matrix: {combat.shape}, thres={threshold}")
    binary = _binarize_one(combat, threshold)

    column_map: dict = {}
    for exp_name, cfg in nordic_exps.items():
        exp_cols = [c for c in binary.columns if c.startswith(f"{exp_name}_")]
        n_ctrl = cfg["n_control"]
        column_map[exp_name] = {
            "ctrl": exp_cols[:n_ctrl],
            "treated": exp_cols[n_ctrl:],
            "cfg": cfg,
        }
    return binary, column_map


def _deseq2_deg_calls(
    df: pd.DataFrame,
    padj_cutoff: float,
    min_abs_lfc: float = 1.5,
) -> tuple[pd.Series, pd.Series]:
    """Identify significant DEGs and their direction.

    Returns (sig_up, sig_down) boolean masks over ``df.index``.
    """
    padj_col = "padj" if "padj" in df.columns else "adj.P.Val"
    lfc_col = "log2FoldChange" if "log2FoldChange" in df.columns else "logFC"
    padj = pd.to_numeric(df[padj_col], errors="coerce")
    lfc = pd.to_numeric(df[lfc_col], errors="coerce")
    sig = (padj < padj_cutoff) & (lfc.abs() >= min_abs_lfc)
    return sig & (lfc > 0), sig & (lfc < 0)


def _load_deseq2_df(path: str) -> pd.DataFrame:
    """Read a DESeq2/limma results CSV, index by gene symbol."""
    df = pd.read_csv(path)
    gene_col = "Gene" if "Gene" in df.columns else df.columns[0]
    df = df.dropna(subset=[gene_col])
    df[gene_col] = df[gene_col].astype(str)
    df = df.drop_duplicates(subset=[gene_col], keep="first")
    return df.set_index(gene_col)


def _binarize_from_deseq2(
    deseq2_path: str,
    padj_cutoff: float,
    min_abs_lfc: float = 1.5,
    init_mode: str = "nan",
) -> tuple[pd.Series, pd.Series]:
    """Build init/final signatures from DESeq2/limma results.

    Parameters
    ----------
    deseq2_path
        Path to ``*_profile.csv`` (for ``init_mode='framework'`` or
        ``'rlog'``) **or** ``*_DESeq2_symbols.csv`` /
        ``*_limma_full_results.csv`` (for ``init_mode='nan'``).
        Profile CSVs contain all columns needed by every mode; plain
        results CSVs lack the extra columns but suffice for
        ``init_mode='nan'``.
    padj_cutoff
        Adjusted p-value threshold for DEG calls.
    min_abs_lfc
        Minimum |log2FoldChange| for DEG calls.
    init_mode
        How to determine the control (init) state:

        ``'nan'``
            All init = NaN.  Only the final state is constrained by
            DEG calls.  Most permissive.

        ``'rlog'``
            Binarize DESeq2 rlog-transformed control expression.
            OFF = rlog < Q25, ON = rlog > median, between = NaN.
            Requires ``rlog_ctrl_mean`` column in the profile CSV.

        ``'framework'``
            Use DESeq2 normalized counts + dispersion + independent
            filtering threshold.  OFF = ctrl_mean_norm < IF threshold,
            ON = ctrl_mean_norm > 2×IF threshold AND dispersion < 0.5,
            uncertain = NaN.  Most stringent.

    Returns
    -------
    (init_sig, final_sig) — pandas Series indexed by gene symbol.
    """
    df = _load_deseq2_df(deseq2_path)
    sig_up, sig_down = _deseq2_deg_calls(df, padj_cutoff, min_abs_lfc)

    init_sig = pd.Series(np.nan, index=df.index, dtype=float)
    final_sig = pd.Series(np.nan, index=df.index, dtype=float)

    # ---- init state ----
    effective_mode = init_mode
    if init_mode == "framework" and "ctrl_mean_norm" not in df.columns:
        effective_mode = "nan"
        log(f"  WARNING: init_mode='framework' requested but 'ctrl_mean_norm' "
            f"missing in {deseq2_path} — falling back to 'nan' init; this "
            f"experiment's init is UNCONSTRAINED, not framework (Audit B4).")
    elif init_mode == "rlog" and "rlog_ctrl_mean" not in df.columns:
        effective_mode = "nan"
        log(f"  WARNING: init_mode='rlog' requested but 'rlog_ctrl_mean' missing "
            f"in {deseq2_path} — falling back to 'nan' init (Audit B4).")

    if effective_mode == "framework":
        ctrl = pd.to_numeric(df["ctrl_mean_norm"], errors="coerce")
        disp = pd.to_numeric(df["dispersion"], errors="coerce")
        ift = pd.to_numeric(df["if_threshold"], errors="coerce").iloc[0]
        off_mask = ctrl < ift
        on_mask = (ctrl > 2 * ift) & (disp < 0.5)
        init_sig[off_mask] = 0.0
        init_sig[on_mask] = 1.0
    elif effective_mode == "rlog":
        rl = pd.to_numeric(df["rlog_ctrl_mean"], errors="coerce")
        q25 = rl.quantile(0.25)
        med = rl.median()
        init_sig[rl < q25] = 0.0
        init_sig[rl > med] = 1.0
    elif effective_mode != "nan":
        raise ValueError(f"Unknown init_mode={init_mode!r}")

    # ---- final state ----
    # DEGs: final state determined by direction of change
    final_sig[sig_up] = 1.0
    final_sig[sig_down] = 0.0

    # Non-DEGs: final = init (no state change observed)
    non_deg = ~sig_up & ~sig_down
    if init_mode != "nan":
        final_sig[non_deg] = init_sig[non_deg]

    return init_sig, final_sig


def _resolve_prebin_file(prebin_dir: Path, template: str, bt: float) -> Path:
    """Locate the pre-binarized NORDic CSV for threshold ``bt`` under prebin_dir.

    Tries both ``str(bt)`` (how binarize_uq_combat.py names files) and the
    ``%g`` form (robust to float noise) before failing with the dir listing.
    """
    for s in (str(bt), f"{bt:g}"):
        cand = prebin_dir / template.format(bin=s)
        if cand.exists():
            return cand
    avail = sorted(p.name for p in prebin_dir.glob("*.csv"))
    raise FileNotFoundError(
        f"No pre-binarized file for bin={bt} in {prebin_dir} "
        f"(template {template!r}); available: {avail}"
    )


def build_experiments_csv(
    experiments: dict,
    output_path: Path,
    *,
    counts_dir: Optional[Path] = None,
    bin_threshold: Union[float, dict] = 0.25,
    mode: str = "per_exp",
    combat_path: Optional[Path] = None,
    prebin_dir: Optional[Path] = None,
    prebin_template: str = "experiments_uq_combat_bin{bin}.csv",
    deseq_overrides: Optional[dict] = None,
    deseq_file: Optional[Path] = None,
    deseq_overrides_init: str = "control",
    collapse_min_determinate: int = 2,
    min_mean_count=0.0,
    deseq2_init_mode: str = "nan",
    deseq2_min_abs_lfc: float = 1.5,
) -> Path:
    """Build a NORDic-format experiments CSV.

    Output schema (rows): 1 header row, 5 metadata rows
    (``annotation/perturbed/perturbation/cell_line/sigid``), then one row
    per gene with values ``"0" / "1" / ""`` (empty = undetermined).

    For each experiment, two columns are written: an ``initial_…`` control
    column (annotation=1) and a ``…`` condition column (annotation=2),
    derived by collapsing replicates via
    :func:`glomerulus.collapse.collapse_signature` (majority vote with
    ``min_determinate``).

    Parameters
    ----------
    experiments
        ``{exp_name: cfg}`` with at least ``perturbed``, ``perturbation``,
        ``cell_line``, ``file``, ``n_control``.
    output_path
        Destination CSV path.
    counts_dir
        Where per-experiment counts CSVs live (resolved against ``cfg['file']``).
        Required unless every experiment is in ``deseq_overrides``.
    bin_threshold
        NORDic binarization threshold in ``[0, 0.5]``. Scalar or
        ``{exp_name: threshold}`` for per-experiment values (only honored
        in ``mode='per_exp'``).
    mode
        ``'per_exp'`` — each experiment binarized in isolation (default).
        ``'pooled'`` — all matrices concatenated then binarized jointly
        with one threshold (cluster default).
        ``'combat'`` — read a single ComBat-corrected matrix and binarize
        once (requires ``combat_path``).
    combat_path
        Path to a ComBat-corrected counts matrix (mode='combat' only).
    deseq_overrides
        ``{exp_name: deseq_column_name}``. Listed experiments use the
        pre-binarized DESeq2 ground-truth instead of NORDic binarization.
        Their control column is the ``Control`` column of ``deseq_file``.
    deseq_file
        Path to ``experiments_DESeq2.csv`` (required if ``deseq_overrides``).
    collapse_min_determinate
        Minimum determinate replicates per gene for `collapse_signature`
        to emit a value.
    """
    deseq_overrides = deseq_overrides or {}
    nordic_exps = {k: v for k, v in experiments.items() if k not in deseq_overrides}

    if isinstance(bin_threshold, (int, float)):
        thresholds = {k: float(bin_threshold) for k in experiments}
    else:
        thresholds = {k: float(bin_threshold[k]) for k in experiments}

    columns: list[dict] = []

    # 1) DESeq2-binarized experiments
    deseq_overrides_init = (deseq_overrides_init or "control").lower()
    if deseq_overrides_init not in ("control", "nan"):
        raise ValueError(
            f"deseq_overrides_init must be 'control' or 'nan', got "
            f"{deseq_overrides_init!r}"
        )
    if deseq_overrides:
        if deseq_file is None:
            raise ValueError("deseq_overrides requires deseq_file")
        deseq_full = pd.read_csv(deseq_file, index_col=0, keep_default_na=False)
        deseq_genes = deseq_full.drop(index=METADATA_ROWS, errors="ignore")
        # init = shared 'Control' background profile (M1) OR all-undetermined NaN
        # (M2). Both share the SAME treated DEG columns from deseq_file, so the
        # two methods differ ONLY in the background cell.
        if deseq_overrides_init == "control":
            if "Control" not in deseq_genes.columns:
                raise ValueError(f"deseq_file {deseq_file} missing 'Control' column")
            deseq_control = deseq_genes["Control"]
        else:
            deseq_control = pd.Series("", index=deseq_genes.index, dtype=object)
        log(f"  deseq_overrides init mode: {deseq_overrides_init}")

        for exp_name, deseq_col in deseq_overrides.items():
            cfg = experiments[exp_name]
            cl = cfg["cell_line"]
            cond_name = f"{cfg['perturbed']}_{cfg['perturbation']}_{cl}"
            init_name = f"initial_{cond_name}"
            if deseq_col not in deseq_genes.columns:
                raise ValueError(
                    f"deseq_overrides['{exp_name}']='{deseq_col}' not in "
                    f"{list(deseq_genes.columns)}"
                )

            columns.append(_make_column(init_name, cl, deseq_control.copy(),
                                        annotation="1"))
            columns.append(_make_column(
                cond_name, cl, deseq_genes[deseq_col],
                annotation="2",
                perturbed=cfg["perturbed"], perturbation=cfg["perturbation"],
            ))
            n_det = int((deseq_genes[deseq_col] != "").sum())
            log(f"  {exp_name} (DESeq2 col={deseq_col}): {n_det} determinate genes")

    # 2) NORDic-binarized experiments (or DESeq2/limma pre-binarized)
    if nordic_exps:
        if mode == "deseq2":
            for exp_name, cfg in nordic_exps.items():
                deseq2_path = cfg.get("deseq2_file")
                if not deseq2_path:
                    raise ValueError(
                        f"mode='deseq2' requires 'deseq2_file' in experiment "
                        f"config for {exp_name}"
                    )
                padj_cutoff = thresholds[exp_name]
                ctrl_sig, treated_sig = _binarize_from_deseq2(
                    deseq2_path, padj_cutoff,
                    min_abs_lfc=deseq2_min_abs_lfc,
                    init_mode=deseq2_init_mode,
                )
                cl = cfg["cell_line"]
                cond_name = f"{cfg['perturbed']}_{cfg['perturbation']}_{cl}"
                init_name = f"initial_{cond_name}"
                columns.append(
                    _make_column(init_name, cl, ctrl_sig, annotation="1")
                )
                columns.append(_make_column(
                    cond_name, cl, treated_sig,
                    annotation="2",
                    perturbed=cfg["perturbed"],
                    perturbation=cfg["perturbation"],
                ))
                n_init = int(ctrl_sig.notna().sum())
                n_final = int(treated_sig.notna().sum())
                log(f"  {exp_name} (DESeq2 padj<{padj_cutoff} "
                    f"|lfc|>={deseq2_min_abs_lfc} init={deseq2_init_mode}): "
                    f"{n_init} init, {n_final} final determinate")
        elif mode == "per_exp":
            if counts_dir is None:
                raise ValueError("mode='per_exp' requires counts_dir")
            binary, column_map = _binarize_per_exp(
                nordic_exps, counts_dir, thresholds,
                min_mean_count=min_mean_count,
            )
        elif mode == "pooled":
            if counts_dir is None:
                raise ValueError("mode='pooled' requires counts_dir")
            binary, column_map = _binarize_pooled(
                nordic_exps, counts_dir, thresholds,
                min_mean_count=min_mean_count,
            )
        elif mode == "combat":
            binary, column_map = _binarize_combat(
                nordic_exps, combat_path, thresholds,
                min_mean_count=min_mean_count,
            )
        elif mode == "prebinarized":
            # Passthrough: read a NORDic CSV that was already binarized offline
            # (e.g. UQ+ComBat + no-qnorm sweep) and select the columns for the
            # experiments in this combo. No re-binarization (and no qnorm).
            if prebin_dir is None:
                raise ValueError("mode='prebinarized' requires prebin_dir")
            bt = sorted(set(thresholds.values()))
            if len(bt) != 1:
                raise ValueError(f"prebinarized mode needs one threshold, got {bt}")
            prebin_path = _resolve_prebin_file(Path(prebin_dir), prebin_template, bt[0])
            log(f"  prebinarized source: {prebin_path}")
            pre = pd.read_csv(prebin_path, index_col=0, keep_default_na=False, dtype=str)
            pre_genes = pre.drop(index=[r for r in METADATA_ROWS if r in pre.index])
            for exp_name, cfg in nordic_exps.items():
                cl = cfg["cell_line"]
                cond_name = f"{cfg['perturbed']}_{cfg['perturbation']}_{cl}"
                init_name = f"initial_{cond_name}"
                for col_name, annotation, is_cond in (
                    (init_name, "1", False), (cond_name, "2", True)
                ):
                    if col_name not in pre_genes.columns:
                        raise ValueError(
                            f"prebinarized file {prebin_path.name} missing column "
                            f"'{col_name}' (have {list(pre_genes.columns)})"
                        )
                    columns.append(_make_column(
                        col_name, cl, pre_genes[col_name],
                        annotation=annotation,
                        perturbed=cfg["perturbed"] if is_cond else "None",
                        perturbation=cfg["perturbation"] if is_cond else "None",
                    ))
                n_det = int((pre_genes[cond_name] != "").sum())
                log(f"  {exp_name} (prebinarized): {n_det} determinate genes in treated")
        else:
            raise ValueError(
                f"Unknown mode={mode!r}; expected "
                f"per_exp|pooled|combat|prebinarized|deseq2"
            )

        if mode in ("per_exp", "pooled", "combat"):
            for exp_name, info in column_map.items():
                cfg = info["cfg"]
                cl = cfg["cell_line"]
                cond_name = f"{cfg['perturbed']}_{cfg['perturbation']}_{cl}"
                init_name = f"initial_{cond_name}"

                ctrl_sig = collapse_signature(
                    binary, info["ctrl"],
                    min_determinate=collapse_min_determinate,
                )
                treated_sig = collapse_signature(
                    binary, info["treated"],
                    min_determinate=collapse_min_determinate,
                )

                columns.append(
                    _make_column(init_name, cl, ctrl_sig, annotation="1")
                )
                columns.append(_make_column(
                    cond_name, cl, treated_sig,
                    annotation="2",
                    perturbed=cfg["perturbed"],
                    perturbation=cfg["perturbation"],
                ))
                n_det = int(treated_sig.notna().sum())
                log(f"  {exp_name}: {n_det} determinate genes in treated")

    # ----- Assemble final CSV -----
    gene_sets = [set(col["genes"].index) - set(METADATA_ROWS) for col in columns]
    all_genes = sorted(set().union(*gene_sets)) if gene_sets else []

    Path(output_path).parent.mkdir(parents=True, exist_ok=True)
    with open(output_path, "w") as f:
        csv_names = [col["csv_name"] for col in columns]
        f.write("Gene," + ",".join(csv_names) + "\n")
        for key in METADATA_ROWS:
            values = [col["meta"].get(key, "") for col in columns]
            f.write(key + "," + ",".join(values) + "\n")
        for gene in all_genes:
            values = []
            for col in columns:
                val = col["genes"].get(gene, "")
                if isinstance(val, pd.Series):
                    val = val.dropna()
                    val = val.iloc[0] if len(val) > 0 else ""
                if val == "" or pd.isna(val):
                    values.append("")
                else:
                    try:
                        values.append(str(int(float(val))))
                    except (ValueError, TypeError):
                        values.append("")
            f.write(gene + "," + ",".join(values) + "\n")

    log(
        f"  Experiments CSV: {len(all_genes)} genes, "
        f"{len(nordic_exps)} NORDic + {len(deseq_overrides)} DESeq2 -> {output_path}"
    )
    return Path(output_path)


# ---------------------------------------------------------------------------
# Single-inference orchestrator
# ---------------------------------------------------------------------------
def run_inference_core(params: dict) -> dict:
    """Run one NORDic inference end-to-end.

    Workflow: build experiments CSV → sanitize gene names → patch
    bonesis → set up output capture + watchdog → call
    ``NORDic.NORDic_NI.functions.network_identification`` → classify the
    output → write the run-log JSON → return the result dict.

    Required params
    ---------------
    experiments        dict {exp_name -> cfg}
    exp_names          list[str], subset of ``experiments`` keys
    string_score       float
    bin_threshold      float | dict[str, float]
    maxclause          int
    seed               int
    taxon_id           int
    disease_cids       list[str]
    network_file       Path
    credentials_dir    Path
    lincs_dir          Path
    counts_dir         Path
    output_dir         Path     (must exist; created by caller)
    results_dir        Path     (where run_{id}.json is written)

    Optional params
    ---------------
    deseq_overrides            dict[str, str], default {}
    deseq_file                 Path | None
    binarize_mode              'per_exp' | 'pooled' | 'combat', default 'per_exp'
    combat_path                Path | None
    iscale                     float | None, default None
    connected                  bool, default False
    timeout_hours              float, default 3
    max_memory_gb              float, default 32
    grounding_timeout_min      float, default 30
    njobs                      int, default 1
    weights                    dict, default {"DS": 3, "CL": 3, "GT": 1}
    bonesis_limit              int, default 100
    bonesis_exact              bool, default False
    force_experiments          bool, default False
    accept_nonRNA              bool, default False
    preserve_network_sign      bool, default True
    run_log_prefix             str, default 'run' — JSON written as
                                                    {prefix}_{run_id}.json.
                                                    Callers set this via a
                                                    module-level constant.
    run_log_filename           str | None — full filename for the result JSON
                                            (overrides run_log_prefix)

    Returns
    -------
    dict with keys: run_id, params, start_time, end_time, outcome,
    wall_time_seconds, network_stats, error.
    """
    # ----- unpack -----
    experiments_full = params["experiments"]
    exp_names = list(params["exp_names"])
    deseq_overrides = dict(params.get("deseq_overrides") or {})

    string_score = float(params["string_score"])
    bin_threshold = params["bin_threshold"]
    maxclause = int(params["maxclause"])
    seed = int(params["seed"])
    iscale = params.get("iscale", None)
    connected = bool(params.get("connected", False))

    taxon_id = params["taxon_id"]
    disease_cids = params["disease_cids"]
    network_file = Path(params["network_file"])
    credentials_dir = Path(params["credentials_dir"])
    lincs_dir = Path(params["lincs_dir"])
    counts_dir = Path(params["counts_dir"])
    output_dir = Path(params["output_dir"])
    results_dir = Path(params["results_dir"])

    binarize_mode = params.get("binarize_mode", "per_exp")
    combat_path = params.get("combat_path")
    prebin_dir = params.get("prebin_dir")
    prebin_template = params.get("prebin_template", "experiments_uq_combat_bin{bin}.csv")
    deseq_file = params.get("deseq_file")

    timeout_hours = float(params.get("timeout_hours", 3))
    max_memory_gb = float(params.get("max_memory_gb", 32))
    grounding_timeout_min = float(params.get("grounding_timeout_min", 30))
    njobs = int(params.get("njobs", 1))

    weights = params.get("weights", {"DS": 3, "CL": 3, "GT": 1})
    bonesis_limit = int(params.get("bonesis_limit", 100))
    bonesis_exact = bool(params.get("bonesis_exact", False))
    force_experiments = bool(params.get("force_experiments", False))
    accept_nonRNA = bool(params.get("accept_nonRNA", False))
    preserve_network_sign = bool(params.get("preserve_network_sign", True))
    min_mean_count = params.get("min_mean_count", 0.0)

    selected_exps = {k: experiments_full[k] for k in exp_names}

    # Microseconds + PID keep run_id unique across concurrently-launched condor
    # jobs: a bare second-resolution stamp collided when many jobs started in the
    # same second, overwriting each other's result_{run_id}.json (cluster 4195).
    run_id = f"{datetime.now().strftime('%Y%m%d_%H%M%S_%f')}_{os.getpid()}"
    result: dict = {
        "run_id": run_id,
        "params": {
            "exp_names": sorted(exp_names),
            "deseq_overrides": dict(deseq_overrides),
            "string_score": string_score,
            "bin_threshold": bin_threshold,
            "maxclause": maxclause,
            "seed": seed,
            "iscale": iscale,
            "connected": connected,
            "binarize_mode": binarize_mode,
        },
        "start_time": datetime.now().isoformat(),
        "outcome": None,
        "wall_time_seconds": None,
        "network_stats": None,
        "error": None,
        "combo_size": len(exp_names),
    }

    output_dir.mkdir(parents=True, exist_ok=True)
    log("=" * 60)
    log(f"RUN {run_id}: {'+'.join(sorted(exp_names))}")
    log(f"  STRING={string_score}  bin={bin_threshold}  maxcl={maxclause}")
    log(f"  Output: {output_dir}")
    log("=" * 60)

    start_time = time.time()
    watchdog: Optional[RunWatchdog] = None
    capture: Optional[OutputCapture] = None
    old_stdout, old_stderr = sys.stdout, sys.stderr
    _prev_cwd = os.getcwd()

    try:
        # 1. Build experiments CSV
        log("--- BUILDING EXPERIMENTS ---")
        exp_csv = output_dir / "experiments.csv"
        build_experiments_csv(
            selected_exps,
            exp_csv,
            counts_dir=counts_dir,
            bin_threshold=bin_threshold,
            mode=binarize_mode,
            combat_path=combat_path,
            prebin_dir=Path(prebin_dir) if prebin_dir else None,
            prebin_template=prebin_template,
            deseq_overrides=deseq_overrides,
            deseq_file=deseq_file,
            deseq_overrides_init=params.get("deseq_overrides_init", "control"),
            min_mean_count=min_mean_count,
            deseq2_init_mode=params.get("deseq2_init_mode", "nan"),
            deseq2_min_abs_lfc=float(params.get("deseq2_min_abs_lfc", 1.5)),
        )

        # 2. Sanitize gene names
        log("--- SANITIZATION ---")
        san_network, san_experiments = sanitize_gene_names(
            network_file, exp_csv, output_dir
        )

        # 3. bonesis hyphen patch
        patch_bonesis_hyphens()

        # 4. Output capture
        capture = OutputCapture(output_dir / "out.log")
        sys.stdout = capture
        sys.stderr = capture

        # 5. Watchdog
        # When the watchdog must SIGTERM us (timeout/memory/grounding), the main
        # process dies before it can write its result JSON — and a Python signal
        # handler can't preempt clingo C-grounding either. So the watchdog thread
        # persists the outcome itself, here, just before the kill (Audit B6).
        def _persist_on_kill(reason):
            result["outcome"] = reason
            result["wall_time_seconds"] = round(time.time() - start_time, 1)
            result["end_time"] = datetime.now().isoformat()
            result["error"] = f"watchdog kill: {reason}"
            results_dir.mkdir(parents=True, exist_ok=True)
            fname = (params.get("run_log_filename")
                     or f"{params.get('run_log_prefix', 'run')}_{run_id}.json")
            with open(results_dir / fname, "w") as f:
                json.dump(result, f, indent=2, default=str)

        watchdog = RunWatchdog(
            pid=os.getpid(),
            timeout_seconds=timeout_hours * 3600,
            max_memory_gb=max_memory_gb,
            capture=capture,
            grounding_timeout_min=grounding_timeout_min,
            on_kill=_persist_on_kill,
        )
        watchdog.start()

        # 6. Network identification
        log("--- NETWORK IDENTIFICATION ---")
        from NORDic.NORDic_NI.functions import network_identification  # noqa: E402

        # Per-job CWD isolation (nan-rule RACE fix): NORDic's zip2df does
        # extractall() -> glob("*.bnet") -> rm -f *.bnet in the CURRENT directory
        # with fixed filenames bn0..bn99.bnet. launcher.py runs every job in ONE
        # shared InitialDir, so concurrent jobs clobber each other's bn*.bnet and
        # import_all_solutions unions different networks' genesets -> NaN cells ->
        # save_grn writes literal "nan". chdir into this job's UNIQUE output_dir so
        # those operations can't collide. Restored in the finally block.
        os.chdir(output_dir)

        solution = network_identification(
            f"{output_dir}/",
            taxon_id,
            path_to_genes=None,
            disgenet_args={
                "credentials": str(credentials_dir / "credentials_DISGENET.txt"),
                "disease_cids": disease_cids,
            },
            string_args={
                "credentials": str(credentials_dir / "credentials_STRING.txt"),
                "score": string_score,
            },
            lincs_args={
                "path_to_lincs": f"{lincs_dir}/",
                "credentials": str(credentials_dir / "credentials_LINCS.txt"),
                "cell_lines": [selected_exps[e]["cell_line"] for e in exp_names],
                "path_to_genes": None,
                "network_fname": None,
                "thres_iscale": iscale,
            },
            edge_args={"tau": 0, "filter": True, "connected": connected},
            sig_args={"bin_thres": (
                bin_threshold if isinstance(bin_threshold, (int, float))
                else next(iter(set(bin_threshold.values())))
            )},
            bonesis_args={
                "limit": bonesis_limit,
                "exact": bonesis_exact,
                "max_maxclause": maxclause,
            },
            weights=weights,
            seed=seed,
            network_fname=san_network,
            experiments_fname=san_experiments,
            njobs=njobs,
            force_experiments=force_experiments,
            accept_nonRNA=accept_nonRNA,
            preserve_network_sign=preserve_network_sign,
        )

        watchdog.stop()
        watchdog.join(timeout=2)
        sys.stdout = old_stdout
        sys.stderr = old_stderr
        capture.close()

        wall = time.time() - start_time
        result["wall_time_seconds"] = round(wall, 1)

        if watchdog.kill_reason:
            result["outcome"] = watchdog.kill_reason
            log(f"Failed: {watchdog.kill_reason} after {wall / 60:.1f}min")
        elif capture.failure_detected:
            result["outcome"] = capture.failure_detected
            log(f"Failed: {capture.failure_detected} after {wall / 60:.1f}min")
        elif solution is None:
            result["outcome"] = "NO_SOLUTION"
            log(f"No solution after {wall / 60:.1f}min")
        else:
            stats = classify_output(output_dir, string_score)
            result["network_stats"] = stats
            if stats["has_solution"] and not stats["is_degenerate"]:
                result["outcome"] = "SUCCESS"
                log(
                    f"SUCCESS! {stats['nodes']} nodes, {stats['edges']} edges "
                    f"(+{stats['positive_edges']}/-{stats['negative_edges']}), "
                    f"{stats['nontrivial_functions']} nontrivial"
                )
            elif stats["has_solution"]:
                result["outcome"] = "DEGENERATE"
                log(
                    f"Degenerate: {stats['nodes']} nodes, "
                    f"{stats['nontrivial_functions']} nontrivial"
                )
            else:
                result["outcome"] = "COMPLETED_NO_BNET"
                log("Completed but no solution.bnet")

    except KeyboardInterrupt:
        wall = time.time() - start_time
        result["outcome"] = "INTERRUPTED"
        result["wall_time_seconds"] = round(wall, 1)
        result["error"] = "KeyboardInterrupt"
        sys.stdout = old_stdout
        sys.stderr = old_stderr
        if capture is not None:
            try:
                capture.close()
            except Exception:
                pass
        log(f"Interrupted after {wall / 60:.1f}min")

    except Exception as exc:
        wall = time.time() - start_time
        result["outcome"] = "ERROR"
        result["wall_time_seconds"] = round(wall, 1)
        result["error"] = f"{type(exc).__name__}: {exc}"
        sys.stdout = old_stdout
        sys.stderr = old_stderr
        if capture is not None:
            try:
                capture.close()
            except Exception:
                pass
        log(f"Error after {wall / 60:.1f}min: {exc}")
        traceback.print_exc()

    finally:
        try:
            os.chdir(_prev_cwd)   # restore CWD (per-job isolation, nan-race fix)
        except Exception:
            pass
        if watchdog is not None:
            try:
                watchdog.stop()
            except Exception:
                pass

    result["end_time"] = datetime.now().isoformat()

    results_dir.mkdir(parents=True, exist_ok=True)
    fname = (
        params.get("run_log_filename")
        or f"{params.get('run_log_prefix', 'run')}_{run_id}.json"
    )
    log_path = results_dir / fname
    with open(log_path, "w") as f:
        json.dump(result, f, indent=2, default=str)
    log(f"Run log saved to {log_path}")

    return result
