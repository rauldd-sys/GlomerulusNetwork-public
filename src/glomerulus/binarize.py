"""Binarization that reuses NORDic's threshold logic WITHOUT re-quantile-normalizing.

NORDic's ``binarize_experiments`` (UTILS/utils_state.py) does three things:

    1. quantile_normalize(data)        # qnorm across samples
    2. per-gene min-max rescale -> [0,1]
    3. threshold by zeta -> {0, 1, NaN}

When the input matrix has already been normalized (here: UQ -> log2(x+pseudo)
-> ComBat), step 1 would normalize the data a *second* time and destroy the
cross-sample comparability ComBat established. ``binarize_no_qnorm`` keeps
steps 2 and 3 verbatim and drops step 1, so the only transform applied to the
already-normalized values is the per-gene min-max + zeta threshold.

The threshold ``thres`` (NORDic's zeta) is the sweep knob and is the *same*
parameter NORDic exposes, so binarized signatures are directly comparable to
the qnorm-based runs at matched zeta.
"""

from __future__ import annotations

import numpy as np
import pandas as pd


def binarize_no_qnorm(
    data: pd.DataFrame,
    thres: float = 0.5,
    strict: bool = True,
) -> pd.DataFrame:
    """Per-gene min-max rescale + zeta threshold, no quantile normalization.

    Mirrors ``NORDic.UTILS.utils_state.binarize_experiments`` (method="binary")
    lines 48-59, omitting the ``quantile_normalize`` call on line 47.

    Parameters
    ----------
    data : pd.DataFrame
        rows/[genes] x cols/[samples]; already-normalized continuous values
        (negatives allowed — the min-max shift handles them).
    thres : float
        zeta in [0, 0.5]. value < thres -> 0, value > 1-thres -> 1, else NaN.
    strict : bool
        If True (NORDic default), the band edges (==thres, ==1-thres) map to
        NaN; if False they map to 0/1.

    Returns
    -------
    pd.DataFrame
        rows/[genes] x cols/[samples] with values in {0, 1, NaN}.
    """
    assert 0 <= thres <= 0.5, "thres (zeta) must be in [0, 0.5]"

    # Per-gene min-max rescale to [0, 1] — identical to NORDic's steps after qnorm.
    min_mat = pd.concat(
        [data.min(axis=1)] * data.shape[1], axis=1, ignore_index=True
    ).values
    sigs = pd.DataFrame(
        data.values - min_mat, index=data.index, columns=data.columns
    )
    max_mat = pd.concat(
        [sigs.max(axis=1)] * sigs.shape[1], axis=1, ignore_index=True
    ).values
    # Genes constant across samples have max_mat == 0 -> inf/nan -> undefined,
    # which is the correct outcome (no dynamic range = no determinate call).
    with np.errstate(divide="ignore", invalid="ignore"):
        signatures = pd.DataFrame(
            sigs.values / max_mat, index=data.index, columns=data.columns
        )

    if strict:
        signatures[signatures < thres] = 0
        signatures[signatures > 1 - thres] = 1
        signatures[(signatures >= thres) & (signatures <= 1 - thres)] = np.nan
    else:
        signatures[signatures <= thres] = 0
        signatures[signatures >= 1 - thres] = 1
        signatures[(signatures > thres) & (signatures < 1 - thres)] = np.nan
    return signatures
