"""
run_all_pcas.py
===============
PCA on final normalized split files using the shared core utilities.

Run directly from anywhere:
    python /path/to/run_all_pcas.py
"""

from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from _pca_core import (  # type: ignore[import-not-found]  # noqa: E402
    OUT_DIR,
    fit_pca,
    load_and_merge_from_split,
    load_combined_counts,
    plot_4panel,
    report_variance,
)


PIPELINE_DIR = Path("/projects/mending/Raul/GlomerulusNetwork/src/02_experiment_dataset/norm_pipeline")
CONFIG_FILE = PIPELINE_DIR / "experiments_config.json"


def run_stage(exp_df, meta, title: str, out_name: str) -> None:
    print(f"Merged matrix: {exp_df.shape[0]} genes x {exp_df.shape[1]} samples")
    log_df = np.log2(exp_df.astype(float) + 1.0)
    df_pca, pca = fit_pca(log_df, n_components=4)
    report_variance(pca)

    out = plot_4panel(
        df_pca,
        meta,
        pca,
        title=title,
        out_path=OUT_DIR / out_name,
    )
    print(f"Plot saved -> {out}")


def main() -> None:
    print("--- Processing Raw Counts (Split Files) ---")
    exp_df, meta = load_and_merge_from_split(CONFIG_FILE, normalize_key="split")
    run_stage(
        exp_df,
        meta,
        title="PCA of log2(raw counts + 1) — split outputs",
        out_name="pca_log_counts_raw_split.png",
    )

    print("\n--- Processing ComBat-seq Counts (Combined) ---")
    exp_df, meta = load_combined_counts(
        CONFIG_FILE,
        block_key="combatseq",
        counts_key="output_counts",
        experiments_key="normalize",
    )
    run_stage(
        exp_df,
        meta,
        title="PCA of log2(ComBat-seq counts + 1) — combined outputs",
        out_name="pca_log_counts_combatseq.png",
    )

    print("\n--- Processing Normalized Counts (Split Files) ---")
    exp_df, meta = load_and_merge_from_split(CONFIG_FILE, normalize_key="normalize")
    run_stage(
        exp_df,
        meta,
        title="PCA of log2(normalized counts + 1) — split outputs",
        out_name="pca_log_counts_normalized_split.png",
    )


if __name__ == "__main__":
    main()
