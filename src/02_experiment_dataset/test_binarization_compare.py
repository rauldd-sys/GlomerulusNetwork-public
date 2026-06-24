"""
Unit tests for `recovery`, `metrics`, and `collapse_signature`.

Run from project root:
    pytest GlomerulusNetwork/src/02_experiment_dataset/test_binarization_compare.py -v
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from glomerulus.collapse import collapse_signature  # noqa: E402
from glomerulus.metrics import metrics, recovery  # noqa: E402


def S(values, index=None):
    """Build a float Series; use None for NaN entries."""
    idx = index if index is not None else [f"g{i + 1}" for i in range(len(values))]
    return pd.Series(
        [np.nan if v is None else float(v) for v in values],
        index=idx,
        dtype=float,
    )


def assert_dict_equal(out: dict, expected: dict) -> None:
    assert out.keys() == expected.keys(), f"key mismatch: {out.keys()} vs {expected.keys()}"
    for k, v in expected.items():
        if isinstance(v, float) and math.isnan(v):
            assert math.isnan(out[k]), f"{k}: expected NaN, got {out[k]}"
        else:
            assert out[k] == v, f"{k}: expected {v}, got {out[k]}"


# --------------------------------------------------------------------------- #
# recovery(test, ref)
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize(
    "ref,test,expected",
    [
        pytest.param(
            S([1, 0, 1, 0]),
            S([1, 0, 1, 0]),
            dict(n_ref_det=4, n_match=4, n_disagree=0, n_test_nan=0,
                 recovery=1.0, miss_rate=0.0),
            id="R1-perfect-match",
        ),
        pytest.param(
            S([1, 0, 1, 0]),
            S([0, 1, 0, 1]),
            dict(n_ref_det=4, n_match=0, n_disagree=4, n_test_nan=0,
                 recovery=0.0, miss_rate=1.0),
            id="R2-full-disagreement",
        ),
        pytest.param(
            S([1, 0, 1, 0]),
            S([1, None, 1, 0]),
            dict(n_ref_det=4, n_match=3, n_disagree=0, n_test_nan=1,
                 recovery=0.75, miss_rate=0.25),
            id="R3-test-nan-counts-as-miss",
        ),
        pytest.param(
            S([1, None, 1, 0]),
            S([0, 0, 1, 0]),
            dict(n_ref_det=3, n_match=2, n_disagree=1, n_test_nan=0,
                 recovery=2 / 3, miss_rate=1 / 3),
            id="R4-ref-nan-positions-ignored",
        ),
        pytest.param(
            S([0, None, 0, 1, 1], index = list("abcde")),
            S([0, 1, 0, 1, None], index = list("abcde")),
            dict(n_ref_det=4, n_match=3, n_disagree=0, n_test_nan=1,
                recovery = 0.75, miss_rate = 0.25),
            id="R6-test-nan-and-extra-ignored",
        ),
        pytest.param(
            S([1, 0, None, 1, 0], index=list("abcde")),
            S([1, None, 0, 0, 0, 1], index=list("abcdef")),
            dict(n_ref_det=4, n_match=2, n_disagree=1, n_test_nan=1,
                 recovery=0.5, miss_rate=0.5),
            id="R5-mixed-nans-and-extra-test-index",
        ),
        pytest.param(
            S([1, 0, 1]),
            S([None, None, None]),
            dict(n_ref_det=3, n_match=0, n_disagree=0, n_test_nan=3,
                 recovery=0.0, miss_rate=1.0),
            id="R7-test-all-nan-at-ref-det",
        ),
    ],
)
def test_recovery(ref, test, expected):
    assert_dict_equal(recovery(test, ref), expected)


def test_recovery_empty_ref():
    """R6 — when ref has no determinate entries, return NaN rates with zero counts."""
    out = recovery(S([1, 0]), S([None, None]))
    assert out["n_ref_det"] == 0
    assert out["n_match"] == 0
    assert out["n_disagree"] == 0
    assert out["n_test_nan"] == 0
    assert math.isnan(out["recovery"])
    assert math.isnan(out["miss_rate"])


# --------------------------------------------------------------------------- #
# metrics(a, b)
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize(
    "a,b,expected",
    [
        pytest.param(
            S([1, 0, 1, 0]),
            S([1, 0, 1, 0]),
            dict(n_shared=4, agreement=1.0, hamming=0.0, euclidean=0.0, jaccard=1.0),
            id="M1-perfect-match",
        ),
        pytest.param(
            S([1, 0, 1, 0]),
            S([0, 1, 0, 1]),
            dict(n_shared=4, agreement=0.0, hamming=1.0, euclidean=2.0, jaccard=0.0),
            id="M2-full-disagreement",
        ),
        pytest.param(
            S([0, 0, 0]),
            S([0, 0, 0]),
            dict(n_shared=3, agreement=1.0, hamming=0.0, euclidean=0.0,
                 jaccard=float("nan")),
            id="M3-all-zero-jaccard-undefined",
        ),
        pytest.param(
            S([1, None, 1, 0]),
            S([1, 0, None, 0]),
            dict(n_shared=2, agreement=1.0, hamming=0.0, euclidean=0.0, jaccard=1.0),
            id="M4-nans-filtered",
        ),
        pytest.param(
            S([1, 1, 0, 0, 1]),
            S([1, 0, 0, 1, 1]),
            dict(n_shared=5, agreement=0.6, hamming=0.4,
                 euclidean=math.sqrt(2), jaccard=0.5),
            id="M5-mixed",
        ),
        pytest.param(
            S([1, 1, None, 0]),
            S([1, 0, 1, None]),
            dict(n_shared=2, agreement=0.5, hamming=0.5, euclidean=1.0, jaccard=0.5),
            id="M8-partial-overlap",
        ),
    ],
)
def test_metrics(a, b, expected):
    assert_dict_equal(metrics(a, b), expected)


def test_metrics_disjoint_indices():
    """M6 — no overlapping genes between a and b."""
    a = S([1, 0], index=["g1", "g2"])
    b = S([1, 0], index=["g3", "g4"])
    out = metrics(a, b)
    assert out["n_shared"] == 0
    for k in ("agreement", "hamming", "euclidean", "jaccard"):
        assert math.isnan(out[k]), f"{k}: expected NaN, got {out[k]}"


def test_metrics_one_side_all_nan():
    """M7 — one side is entirely NaN, mask is empty."""
    out = metrics(S([None, None, None]), S([1, 0, 1]))
    assert out["n_shared"] == 0
    for k in ("agreement", "hamming", "euclidean", "jaccard"):
        assert math.isnan(out[k]), f"{k}: expected NaN, got {out[k]}"


# --------------------------------------------------------------------------- #
# collapse_signature(binary_df, cols, min_determinate)
# --------------------------------------------------------------------------- #


def D(rows: list[list], cols: list[str] | None = None,
      gene_idx: list[str] | None = None) -> pd.DataFrame:
    """Build a small binarized DataFrame. None entries become NaN.

    rows[i] is the per-replicate vector for gene i. cols defaults to
    s1, s2, ... so the same names can be passed to collapse_signature.
    """
    if cols is None:
        n = len(rows[0]) if rows else 0
        cols = [f"s{i + 1}" for i in range(n)]
    if gene_idx is None:
        gene_idx = [f"g{i + 1}" for i in range(len(rows))]
    data = [[np.nan if v is None else float(v) for v in r] for r in rows]
    return pd.DataFrame(data, index=gene_idx, columns=cols)


def _is_nan(x) -> bool:
    return isinstance(x, float) and math.isnan(x)


@pytest.mark.parametrize(
    "replicates,min_det,expected",
    [
        pytest.param([1, 1, 1],       2, 1.0, id="C1-unanimous-up"),
        pytest.param([0, 0, 0],       2, 0.0, id="C2-unanimous-down"),
        pytest.param([1, 1, 0],       2, 1.0, id="C3-majority-2-of-3"),
        pytest.param([1, 1, None],    2, 1.0, id="C4-majority-with-nan"),
        pytest.param([0, 1, None],    2, float("nan"), id="C5-tie-with-nan"),
        pytest.param([1, None, None], 2, float("nan"), id="C6-below-floor"),
        pytest.param([None, None, None], 2, float("nan"), id="C7-all-nan"),
        pytest.param([1, 1, 0, 0],    2, float("nan"), id="C8-tie-4-of-4"),
        pytest.param([1, 1, 1, 0],    2, 1.0, id="C9-majority-3-of-4"),
        pytest.param([1, 1, None, None], 3, float("nan"), id="C10-floor-3-with-2-det"),
        pytest.param([1, None, None], 1, 1.0, id="C11-floor-1-allows-single"),
    ],
)
def test_collapse_signature_single_gene(replicates, min_det, expected):
    df = D([replicates])
    out = collapse_signature(df, list(df.columns), min_determinate=min_det)
    assert out.index.tolist() == ["g1"]
    got = out.iloc[0]
    if _is_nan(expected):
        assert _is_nan(got), f"expected NaN, got {got}"
    else:
        assert got == expected, f"expected {expected}, got {got}"


def test_collapse_signature_subsets_cols():
    """When binary_df has both control + treated columns, calling with only
    treated cols must return the per-gene call from the treated subset and
    completely ignore the control columns."""
    # 4 genes, 2 control + 3 treated cols.
    df = D(
        rows=[
            # ctrl1 ctrl2 trt1 trt2 trt3
            [0,    0,    1,   1,   1],     # g1: treated unanimous up -> 1
            [1,    1,    0,   0,   0],     # g2: treated unanimous down -> 0
            [1,    1,    1,   1,   0],     # g3: treated majority up -> 1
            [1,    1,    0,   1,   None],  # g4: treated tie among determinate -> NaN
        ],
        cols=["c1", "c2", "t1", "t2", "t3"],
    )
    treated_cols = ["t1", "t2", "t3"]
    out = collapse_signature(df, treated_cols)
    assert out.loc["g1"] == 1.0
    assert out.loc["g2"] == 0.0
    assert out.loc["g3"] == 1.0
    assert _is_nan(out.loc["g4"])

    # Sanity: changing control values must not alter the treated call.
    df_alt = df.copy()
    df_alt.loc[:, ["c1", "c2"]] = [[1, 1], [0, 0], [0, 0], [0, 0]]
    out_alt = collapse_signature(df_alt, treated_cols)
    pd.testing.assert_series_equal(out, out_alt)
