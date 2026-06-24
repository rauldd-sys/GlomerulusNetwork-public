"""
run_all_rle.py
===============
RLE plots for raw split, ComBat-seq combined, and normalized split counts.

Run directly:
    python /path/to/run_all_rle.py
"""

from pathlib import Path
import sys

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

sys.path.insert(0, str(Path(__file__).resolve().parent))

from _pca_core import (  # type: ignore[import-not-found]  # noqa: E402
    OUT_DIR,
    load_and_merge_from_split,
    load_combined_counts,
)

PIPELINE_DIR = Path("/projects/mending/Raul/GlomerulusNetwork/src/02_experiment_dataset/norm_pipeline")
CONFIG_FILE = PIPELINE_DIR / "experiments_config.json"


def rle_plot(exp_df: pd.DataFrame, meta: pd.DataFrame, title: str, out_name: str) -> None:
    # Log2 transform to stabilize variance for plotting.
    log_df = np.log2(exp_df.astype(float) + 1.0)

    # Drop genes with zero variance to avoid flattening the RLE plot.
    var = log_df.var(axis=1)
    log_df = log_df.loc[var > 0]
    if log_df.empty:
        print("!!! WARNING: No non-zero-variance genes available for RLE plot.")
        return

    gene_medians = log_df.median(axis=1)
    rle = log_df.sub(gene_medians, axis=0)

    plot_df = rle.T
    plot_df["sample"] = plot_df.index.astype(str)
    plot_df = plot_df.melt(id_vars="sample", var_name="gene", value_name="rle")

    sample_order = None
    if meta is not None and not meta.empty:
        meta_plot = meta.reset_index()
        if "sample" not in meta_plot.columns:
            meta_plot = meta_plot.rename(columns={"index": "sample"})
        meta_plot["sample"] = meta_plot["sample"].astype(str)
        meta_plot = meta_plot.drop_duplicates("sample")
        sample_order = meta_plot["sample"].tolist()

    plt.figure(figsize=(14, 6))
    sns.boxplot(
        data=plot_df,
        x="sample",
        y="rle",
        order=sample_order,
        showfliers=False,
    )
    plt.axhline(0, color="black", linewidth=0.8)
    plt.title(title)
    plt.xlabel("Sample")
    plt.ylabel("RLE (log2(count+1) - gene median)")
    plt.xticks(rotation=90, fontsize=8)
    # No condition coloring; keep the plot clean and comparable across stages.
    plt.tight_layout()
    out_path = OUT_DIR / out_name
    plt.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close()
    print(f"Plot saved -> {out_path}")


def main() -> None:
    print("--- RLE: Raw Counts (Split Files) ---")
    exp_df, meta = load_and_merge_from_split(CONFIG_FILE, normalize_key="split")
    rle_plot(
        exp_df,
        meta,
        title="RLE of log2(raw counts + 1) — split outputs",
        out_name="rle_raw_split.png",
    )

    print("\n--- RLE: ComBat-seq Counts (Combined) ---")
    exp_df, meta = load_combined_counts(
        CONFIG_FILE,
        block_key="combatseq",
        counts_key="output_counts",
        experiments_key="normalize",
    )
    rle_plot(
        exp_df,
        meta,
        title="RLE of log2(ComBat-seq counts + 1) — combined outputs",
        out_name="rle_combatseq.png",
    )

    print("\n--- RLE: Normalized Counts (Split Files) ---")
    exp_df, meta = load_and_merge_from_split(CONFIG_FILE, normalize_key="normalize")
    rle_plot(
        exp_df,
        meta,
        title="RLE of log2(normalized counts + 1) — split outputs",
        out_name="rle_normalized_split.png",
    )


if __name__ == "__main__":
    main()
