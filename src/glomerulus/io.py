"""Generic IO helpers for normalized-counts CSV files."""

from __future__ import annotations

from pathlib import Path

import pandas as pd


def load_counts(path: Path) -> pd.DataFrame:
    """Load a per-experiment normalised-counts CSV (gene rows, sample cols)."""
    df = pd.read_csv(path, index_col=0)
    return df.apply(pd.to_numeric, errors="coerce")
