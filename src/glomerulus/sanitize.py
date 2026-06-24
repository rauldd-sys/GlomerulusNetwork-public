"""Gene-name sanitization for pyeda/BONESIS compatibility.

pyeda parses variable names containing '-' as subtraction, so any gene name
with a hyphen must be rewritten to use an underscore before reaching the
ASP solver. This module rewrites both the prior-network TSV and the
experiments CSV in lockstep so the two stay aligned.
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import Tuple

import pandas as pd


def sanitize_gene_names(
    network_path: Path,
    experiments_path: Path,
    output_dir: Path,
) -> Tuple[str, str]:
    """Replace hyphens with underscores in gene names; write to output_dir.

    Returns paths to sanitized copies of the input files.
    """
    san_net = output_dir / Path(network_path).name
    san_exp = output_dir / ("sanitized_" + Path(experiments_path).name)

    try:
        net_df = pd.read_csv(network_path, sep="\t")
    except pd.errors.EmptyDataError as e:
        abs_path = os.path.abspath(network_path)
        size = os.path.getsize(network_path) if os.path.exists(network_path) else -1
        raise RuntimeError(
            f"Failed to read {abs_path}. "
            f"Exists={os.path.exists(network_path)}, Size={size} bytes"
        ) from e

    net_df["preferredName_A"] = net_df["preferredName_A"].str.replace(
        "-", "_", regex=False
    )
    net_df["preferredName_B"] = net_df["preferredName_B"].str.replace(
        "-", "_", regex=False
    )
    net_df.to_csv(san_net, sep="\t", index=False)

    # keep_default_na=False preserves literal "None" strings in metadata rows
    exp_df = pd.read_csv(experiments_path, index_col=0, keep_default_na=False)
    exp_df.index = exp_df.index.str.replace("-", "_", regex=False)
    exp_df.to_csv(san_exp)

    return str(san_net), str(san_exp)
