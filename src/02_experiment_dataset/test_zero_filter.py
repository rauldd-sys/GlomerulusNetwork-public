"""
Unit tests for independent filtering and its effect on binarization.

Tests:
1. ``_filter_low_expression`` with various modes (mean threshold, allzero, none).
2. ``find_independent_filter_threshold`` returns sensible adaptive thresholds.
3. End-to-end: dropout zeros inflate determinate counts, filter fixes it.

Run from project root:
    pytest src/02_experiment_dataset/test_zero_filter.py -v
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from glomerulus.orchestration import (  # noqa: E402
    _filter_low_expression,
    _binarize_one,
    find_independent_filter_threshold,
    _resolve_min_mean_count,
)


# ── helpers ────────────────────────────────────────────────────────────── #

def _counts(rows, genes=None, samples=None):
    if genes is None:
        genes = [f"gene{i+1}" for i in range(len(rows))]
    if samples is None:
        n = len(rows[0]) if rows else 0
        samples = [f"s{i+1}" for i in range(n)]
    return pd.DataFrame(rows, index=genes, columns=samples, dtype=float)


def _n_determinate(binary_df):
    return int((binary_df.notna().any(axis=1)).sum())


# ── _filter_low_expression ─────────────────────────────────────────────── #

class TestFilterLowExpression:

    def test_allzero_mode_drops_only_allzero(self):
        df = _counts([
            [100, 200, 300],   # expressed
            [0,   0,   0],     # all-zero → drop
            [50,  0,   10],    # partial → keep
        ])
        out = _filter_low_expression(df, min_mean_count=0.0)
        assert list(out.index) == ["gene1", "gene3"]

    def test_mean_threshold_drops_low_expression(self):
        df = _counts([
            [100, 200, 300],   # mean=200 → keep
            [1,   0,   2],     # mean=1.0 → drop at threshold 5
            [10,  20,  30],    # mean=20  → keep
        ])
        out = _filter_low_expression(df, min_mean_count=5.0)
        assert list(out.index) == ["gene1", "gene3"]

    def test_mean_threshold_keeps_borderline(self):
        df = _counts([
            [10, 10, 10],  # mean=10 → keep at threshold 10
            [9,  10, 10],  # mean=9.67 → drop at threshold 10
        ])
        out = _filter_low_expression(df, min_mean_count=10.0)
        assert list(out.index) == ["gene1"]

    def test_negative_threshold_no_filtering(self):
        """min_mean_count < 0 means no filtering at all."""
        df = _counts([[0, 0, 0], [1, 2, 3]])
        out = _filter_low_expression(df, min_mean_count=-1.0)
        # Even all-zero genes kept
        assert out.shape == df.shape

    def test_keeps_all_when_above_threshold(self):
        df = _counts([[10, 20, 30], [40, 50, 60]])
        out = _filter_low_expression(df, min_mean_count=5.0)
        pd.testing.assert_frame_equal(out, df)

    def test_empty_dataframe(self):
        df = pd.DataFrame(dtype=float)
        out = _filter_low_expression(df, min_mean_count=10.0)
        assert out.shape == (0, 0)

    def test_preserves_column_order(self):
        df = _counts([[10, 20], [0, 0], [30, 40]], samples=["ctrl1", "treat1"])
        out = _filter_low_expression(df, min_mean_count=0.0)
        assert list(out.columns) == ["ctrl1", "treat1"]


# ── _resolve_min_mean_count ────────────────────────────────────────────── #

class TestResolveMinMeanCount:

    def _dummy_df(self):
        np.random.seed(42)
        return pd.DataFrame(
            np.random.poisson(500, size=(20, 6)).astype(float),
            index=[f"g{i}" for i in range(20)],
            columns=["c1", "c2", "c3", "t1", "t2", "t3"],
        )

    def test_none_returns_negative(self):
        df = self._dummy_df()
        assert _resolve_min_mean_count(None, "EXP", df, ["c1"], ["t1"]) == -1.0

    def test_allzero_string_returns_zero(self):
        df = self._dummy_df()
        assert _resolve_min_mean_count("allzero", "EXP", df, ["c1"], ["t1"]) == 0.0

    def test_float_passthrough(self):
        df = self._dummy_df()
        assert _resolve_min_mean_count(10.0, "EXP", df, ["c1"], ["t1"]) == 10.0

    def test_dict_lookup(self):
        df = self._dummy_df()
        d = {"EXP_A": 1.5, "EXP_B": 2.0}
        assert _resolve_min_mean_count(d, "EXP_A", df, ["c1"], ["t1"]) == 1.5
        assert _resolve_min_mean_count(d, "EXP_B", df, ["c1"], ["t1"]) == 2.0
        assert _resolve_min_mean_count(d, "MISSING", df, ["c1"], ["t1"]) == 0.0

    def test_auto_returns_positive(self):
        df = self._dummy_df()
        val = _resolve_min_mean_count(
            "auto", "EXP", df, ["c1", "c2", "c3"], ["t1", "t2", "t3"]
        )
        assert val >= 0


# ── find_independent_filter_threshold ──────────────────────────────────── #

class TestFindThreshold:

    def test_returns_sensible_value(self):
        np.random.seed(42)
        real = np.random.poisson(500, size=(50, 6)).astype(float)
        low = np.random.poisson(1, size=(50, 6)).astype(float)
        data = np.vstack([real, low])
        genes = [f"real_{i}" for i in range(50)] + [f"low_{i}" for i in range(50)]
        df = pd.DataFrame(data, index=genes,
                          columns=["c1", "c2", "c3", "t1", "t2", "t3"])
        threshold = find_independent_filter_threshold(
            df, ["c1", "c2", "c3"], ["t1", "t2", "t3"]
        )
        assert 0 <= threshold <= 15, f"Threshold {threshold} outside expected range"


# ── Dropout artifact in binarization ───────────────────────────────────── #

class TestDropoutArtifact:

    @staticmethod
    def _make_rescued_experiment():
        np.random.seed(42)
        n_ctrl, n_treat = 3, 3
        cols = [f"ctrl{i+1}" for i in range(n_ctrl)] + \
               [f"treat{i+1}" for i in range(n_treat)]
        real = np.random.poisson(lam=500, size=(5, 6)).astype(float)
        rescued_ctrl = np.zeros((5, n_ctrl))
        rescued_treat = np.random.poisson(lam=300, size=(5, n_treat)).astype(float)
        rescued = np.hstack([rescued_ctrl, rescued_treat])
        allzero = np.zeros((2, 6))
        data = np.vstack([real, rescued, allzero])
        genes = [f"real_{i+1}" for i in range(5)] + \
                [f"rescued_{i+1}" for i in range(5)] + \
                [f"zero_{i+1}" for i in range(2)]
        return pd.DataFrame(data, index=genes, columns=cols)

    def test_unfiltered_rescued_genes_become_determinate(self):
        df = self._make_rescued_experiment()
        binary = _binarize_one(df, threshold=0.10)
        rescued_rows = binary.loc[[f"rescued_{i+1}" for i in range(5)]]
        det_any = rescued_rows.notna().any(axis=1)
        assert det_any.all(), "Every rescued gene should have determinate calls"
        ctrl_cols = [c for c in binary.columns if c.startswith("ctrl")]
        rescued_ctrl = rescued_rows[ctrl_cols]
        assert (rescued_ctrl == 0).all().all()

    def test_allzero_filter_removes_zeros_keeps_rescued(self):
        df = self._make_rescued_experiment()
        filtered = _filter_low_expression(df, min_mean_count=0.0)
        assert filtered.shape[0] == 10
        assert "zero_1" not in filtered.index
        assert "rescued_1" in filtered.index

    def test_mean_filter_removes_rescued_and_zeros(self):
        """With mean threshold high enough, rescued genes (low counts in
        half the samples) are also removed."""
        df = self._make_rescued_experiment()
        # rescued genes: mean ~150 (300 in 3 samples, 0 in 3) → mean ~150
        # real genes: mean ~500
        # Use threshold 200 to cut rescued genes
        filtered = _filter_low_expression(df, min_mean_count=200.0)
        assert "zero_1" not in filtered.index
        assert "rescued_1" not in filtered.index
        assert "real_1" in filtered.index

    def test_one_sided_zeros_are_the_problem(self):
        np.random.seed(99)
        cols = ["c1", "c2", "c3", "t1", "t2", "t3"]
        normal = np.random.poisson(500, size=(5, 6)).astype(float)
        artifact = np.hstack([
            np.zeros((5, 3)),
            np.random.poisson(400, size=(5, 3)).astype(float),
        ])
        df = pd.DataFrame(
            np.vstack([normal, artifact]),
            index=[f"normal_{i}" for i in range(5)] + [f"artifact_{i}" for i in range(5)],
            columns=cols,
        )
        binary = _binarize_one(df, threshold=0.10)
        artifact_rows = binary.loc[[f"artifact_{i}" for i in range(5)]]
        det_any = artifact_rows.notna().any(axis=1)
        assert det_any.all()
        avg_det = artifact_rows.notna().sum(axis=1).mean()
        assert avg_det >= 3

    def test_symmetric_expression_stays_nan(self):
        data = np.array([[500, 510, 490, 505, 495, 500]], dtype=float)
        df = pd.DataFrame(data, index=["flat_gene"],
                          columns=["c1", "c2", "c3", "t1", "t2", "t3"])
        binary = _binarize_one(df, threshold=0.10)
        assert binary.isna().all(axis=1).iloc[0]

    def test_det_count_reduced_by_mean_filter(self):
        df = self._make_rescued_experiment()
        binary_unfiltered = _binarize_one(df, threshold=0.10)
        n_det_unfiltered = _n_determinate(binary_unfiltered)

        filtered = _filter_low_expression(df, min_mean_count=0.0)
        binary_filtered = _binarize_one(filtered, threshold=0.10)
        n_det_filtered = _n_determinate(binary_filtered)

        assert n_det_filtered < n_det_unfiltered


# ── Edge cases for _binarize_one ───────────────────────────────────────── #

class TestBinarizeOneBasic:

    def test_output_values_are_binary_or_nan(self):
        df = _counts([[100, 200, 50, 300], [500, 10, 20, 600], [50, 50, 50, 50]])
        binary = _binarize_one(df, threshold=0.20)
        unique_vals = set(binary.values.flatten())
        valid = {0.0, 1.0}
        for v in unique_vals:
            if not (v in valid or (isinstance(v, float) and math.isnan(v))):
                pytest.fail(f"Unexpected value {v} in binarized output")

    def test_preserves_index_and_columns(self):
        df = _counts([[100, 200], [300, 400]], genes=["VASN", "LATS2"],
                     samples=["ctrl1", "treat1"])
        binary = _binarize_one(df, threshold=0.10)
        assert list(binary.index) == ["VASN", "LATS2"]
        assert list(binary.columns) == ["ctrl1", "treat1"]

    def test_threshold_zero(self):
        df = _counts([[100, 200, 300], [400, 100, 500]])
        binary = _binarize_one(df, threshold=0.0)
        assert binary.shape == df.shape
