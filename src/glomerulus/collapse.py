"""Collapse per-replicate binarized calls into a single per-gene signature."""

from __future__ import annotations

import numpy as np
import pandas as pd


def collapse_signature(
    binary_df: pd.DataFrame,
    cols: list[str],
    min_determinate: int = 2,
) -> pd.Series:
    """Collapse per-replicate {0,1,NaN} calls into a per-gene signature.

    Strict majority among determinate replicates, with a floor on the number
    of determinate samples. Ties (mean exactly 0.5) return NaN.

    Examples (3-replicate cases):
      [1, 1, 1]       -> 1  (unanimous)
      [1, 1, NaN]     -> 1  (2/2 of determinate agree)
      [1, 1, 0]       -> 1  (2/3 majority)
      [0, 1, NaN]     -> NaN (tie among determinate)
      [1, NaN, NaN]   -> NaN (below min_determinate floor)
      [NaN, NaN, NaN] -> NaN
    """
    sub = binary_df[cols]
    n_det = sub.notna().sum(axis=1)
    sig_mean = sub.mean(axis=1, skipna=True)
    sig = pd.Series(np.nan, index=sub.index)
    enough = n_det >= min_determinate
    sig[enough & (sig_mean > 0.5)] = 1
    sig[enough & (sig_mean < 0.5)] = 0
    return sig
