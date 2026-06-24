"""Generic agreement/recovery metrics on binary signatures with NaNs."""

from __future__ import annotations

import numpy as np
import pandas as pd


def metrics(a: pd.Series, b: pd.Series) -> dict:
    """Symmetric agreement on jointly-determinate positions.

    NaN in either side -> position ignored. No notion of "ground truth"
    here; use this for comparing two binarizations of the same data.
    """
    a, b = a.align(b, join="outer")
    mask = a.notna() & b.notna()
    n = int(mask.sum())
    if n == 0:
        return {
            "n_shared": 0,
            "agreement": np.nan,
            "hamming": np.nan,
            "euclidean": np.nan,
            "jaccard": np.nan,
        }
    aa = a[mask].astype(int).values
    bb = b[mask].astype(int).values
    disagree = int((aa != bb).sum())
    inter = int(((aa == 1) & (bb == 1)).sum())
    union = int(((aa == 1) | (bb == 1)).sum())
    return {
        "n_shared": n,
        "agreement": 1.0 - disagree / n,
        "hamming": disagree / n,
        "euclidean": float(np.sqrt(disagree)),
        "jaccard": (inter / union) if union > 0 else np.nan,
    }


def recovery(test: pd.Series, ref: pd.Series) -> dict:
    """Recovery of ref-determinate calls by `test`. NaN in test counts as a miss.

    Genes outside ref's determinate set are ignored entirely.
    """
    test, ref = test.align(ref, join="outer")
    ref_det = ref.notna()
    n_ref = int(ref_det.sum())
    if n_ref == 0:
        return {
            "n_ref_det": 0,
            "n_match": 0,
            "n_disagree": 0,
            "n_test_nan": 0,
            "recovery": np.nan,
            "miss_rate": np.nan,
        }
    rr = ref[ref_det]
    tt = test[ref_det]
    test_det = tt.notna()
    n_test_nan = int((~test_det).sum())
    rr_d = rr[test_det].astype(int).values
    tt_d = tt[test_det].astype(int).values
    n_match = int((rr_d == tt_d).sum())
    n_disagree = int((rr_d != tt_d).sum())
    return {
        "n_ref_det": n_ref,
        "n_match": n_match,
        "n_disagree": n_disagree,
        "n_test_nan": n_test_nan,
        "recovery": n_match / n_ref,
        "miss_rate": (n_disagree + n_test_nan) / n_ref,
    }
