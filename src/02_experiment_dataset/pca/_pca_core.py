"""
_pca_core.py
============
Shared helpers for the three batch-effect PCA scripts:
  - pca_batch_check.py  (rank / Spearman space)
  - pca_log_counts.py   (log2(x+1))
  - pca_vst.py          (DESeq2 variance-stabilizing transformation)

Centralises: experiment metadata, load-and-merge logic, network-gene
filtering, PCA fitting (4 components), and 4-panel plotting.
"""

from __future__ import annotations

from pathlib import Path
import json

import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler


PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = PROJECT_ROOT / "data" / "podocyte_data"
COUNTS_DIR = DATA_DIR / "normalized_counts"
RLOG_DIR = DATA_DIR / "rlog_counts"
TPM_DIR = PROJECT_ROOT / "models" / "podocyte" / "tpm"
NETWORK_FILE = DATA_DIR / "network_pkn_w_podocyte_genesets.tsv"
STRING_SCORE = 0.5

OUT_DIR = Path(__file__).resolve().parent / "plots"
OUT_DIR.mkdir(exist_ok=True)


EXPERIMENTS = {
    "VASN_KD": {
        "norm_file": COUNTS_DIR / "NGS21-103_PARCC_normalized_counts.csv",
        "rlog_file":  RLOG_DIR    / "NGS21-103_PARCC_rlog.csv",
        "tpm_file":  TPM_DIR     / "NGS21-103_PARCC_tpm.csv",
        "study": "PARCC (NGS21-103)",
        "n_control": 3,
        "perturbed": "VASN",
        "perturbation": "KD",
    },
    "LATS2_OE": {
        "norm_file": COUNTS_DIR / "GSE114987_LATS2_normalized_counts.csv",
        "rlog_file":  RLOG_DIR    / "GSE114987_LATS2_rlog.csv",
        "tpm_file":  TPM_DIR     / "GSE114987_LATS2_tpm.csv",
        "study": "GSE114987",
        "n_control": 4,
        "perturbed": "LATS2",
        "perturbation": "OE",
    },
    "RARRES1_OE": {
        "norm_file": COUNTS_DIR / "GSE151484_RARRES1_OE_normalized_counts.csv",
        "rlog_file":  RLOG_DIR    / "GSE151484_RARRES1_OE_rlog.csv",
        "tpm_file":  TPM_DIR     / "GSE151484_RARRES1_OE_tpm.csv",
        "study": "GSE151484",
        "n_control": 3,
        "perturbed": "RARRES1",
        "perturbation": "OE",
    },
    "GPR124_OE": {
        "norm_file": COUNTS_DIR / "GSE280773_GPR124_normalized_counts.csv",
        "rlog_file":  RLOG_DIR    / "GSE280773_GPR124_rlog.csv",
        "tpm_file":  TPM_DIR     / "GSE280773_GPR124_tpm.csv",
        "study": "GSE280773",
        "n_control": 3,
        "perturbed": "GPR124",
        "perturbation": "OE",
    },
}


def load_and_merge(file_key: str = "norm_file") -> tuple[pd.DataFrame, pd.DataFrame]:
    """Outer-join all per-experiment matrices into one [genes x samples].

    `file_key` selects which path field of each EXPERIMENTS entry to read
    (e.g. "norm_file", "rlog_file"). Add a new key to every experiment dict
    to load a different processed counts variant (e.g. "combat_file").
    """
    exp_lst, meta_rows = [], []
    for name, cfg in EXPERIMENTS.items():
        df = pd.read_csv(cfg[file_key], index_col=0)
        df = df.apply(pd.to_numeric, errors="coerce")
        exp_lst.append(df)
        n_ctrl = cfg["n_control"]
        for i, sample in enumerate(df.columns):
            meta_rows.append(
                {
                    "sample": sample,
                    "experiment": name,
                    "study": cfg["study"],
                    "perturbed": cfg["perturbed"],
                    "perturbation": cfg["perturbation"],
                    "condition": "Control" if i < n_ctrl else "Treated",
                }
            )
    exp_df = exp_lst[0].join(exp_lst[1:], how="outer")
    meta = pd.DataFrame(meta_rows).set_index("sample").loc[exp_df.columns]
    return exp_df, meta


def load_and_merge_from_split(config_path: Path, normalize_key: str = "normalize") -> tuple[pd.DataFrame, pd.DataFrame]:
    """Merge split normalized files using the norm pipeline config.

    The split files include a small metadata header block (annotation/perturbed/
    perturbation/cell_line/sigid). Those rows are removed before numeric parsing.
    """
    if not config_path.exists():
        raise FileNotFoundError(f"Config file not found: {config_path}")

    with open(config_path, "r") as f:
        config = json.load(f)

    if normalize_key not in config or "experiments" not in config[normalize_key]:
        raise KeyError(f"Missing '{normalize_key} -> experiments' block in config")

    config_dir = config_path.parent
    output_dir = Path(config[normalize_key]["output_dir"])
    experiments = config[normalize_key]["experiments"]

    meta_rows = []
    exp_lst = []
    meta_rows_to_drop = {"annotation", "perturbed", "perturbation", "cell_line", "sigid"}

    for exp in experiments:
        exp_id = exp["id"]
        fname = exp.get("fname")
        if not fname:
            continue

        file_path = (config_dir / output_dir / fname).resolve()
        df = pd.read_csv(file_path, index_col=0, low_memory=False)
        df = df.loc[~df.index.isin(meta_rows_to_drop)]
        df = df.apply(pd.to_numeric, errors="coerce")
        exp_lst.append(df)

        ctrl = set(exp.get("ctrl", []))
        treat = set(exp.get("treat", []))
        for sample in df.columns:
            if sample in ctrl:
                condition = "Control"
            elif sample in treat:
                condition = "Treated"
            else:
                condition = "Unknown"
            meta_rows.append(
                {
                    "sample": sample,
                    "experiment": exp_id,
                    "study": exp_id,
                    "perturbed": exp.get("perturbed"),
                    "perturbation": exp.get("perturbation"),
                    "condition": condition,
                    "batch": exp.get("cell_line", exp_id),
                }
            )

    exp_df = exp_lst[0].join(exp_lst[1:], how="outer")
    meta = pd.DataFrame(meta_rows).set_index("sample").loc[exp_df.columns]
    return exp_df, meta


def load_combined_counts(
    config_path: Path,
    block_key: str,
    counts_key: str,
    experiments_key: str = "normalize",
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Load a combined counts matrix and build metadata from experiments.

    `block_key` points to the config block with the counts path (e.g. "combatseq").
    `counts_key` is the key of the combined counts file within that block.
    `experiments_key` selects which experiment list to use for metadata.
    """
    if not config_path.exists():
        raise FileNotFoundError(f"Config file not found: {config_path}")

    with open(config_path, "r") as f:
        config = json.load(f)

    if block_key not in config or counts_key not in config[block_key]:
        raise KeyError(f"Missing '{block_key} -> {counts_key}' block in config")
    if experiments_key not in config or "experiments" not in config[experiments_key]:
        raise KeyError(f"Missing '{experiments_key} -> experiments' block in config")

    config_dir = config_path.parent
    counts_path = (config_dir / Path(config[block_key][counts_key])).resolve()

    df = pd.read_csv(counts_path, index_col=0, low_memory=False)
    df = df.loc[~df.index.isin({"annotation", "perturbed", "perturbation", "cell_line", "sigid"})]
    df = df.apply(pd.to_numeric, errors="coerce")

    meta_rows = []
    experiments = config[experiments_key]["experiments"]
    seen = set()
    for exp in experiments:
        exp_id = exp["id"]
        ctrl = set(exp.get("ctrl", []))
        treat = set(exp.get("treat", []))
        for sample in ctrl.union(treat):
            if sample not in df.columns or sample in seen:
                continue
            condition = "Control" if sample in ctrl else "Treated"
            meta_rows.append(
                {
                    "sample": sample,
                    "experiment": exp_id,
                    "study": exp_id,
                    "perturbed": exp.get("perturbed"),
                    "perturbation": exp.get("perturbation"),
                    "condition": condition,
                    "batch": exp.get("cell_line", exp_id),
                }
            )
            seen.add(sample)

    for sample in df.columns:
        if sample in seen:
            continue
        meta_rows.append(
            {
                "sample": sample,
                "experiment": "Unknown",
                "study": "Unknown",
                "perturbed": None,
                "perturbation": None,
                "condition": "Unknown",
                "batch": "Unknown",
            }
        )

    meta = pd.DataFrame(meta_rows).set_index("sample").loc[df.columns]
    return df, meta


def restrict_to_network_genes(exp_df: pd.DataFrame) -> pd.DataFrame:
    """Filter to genes present in the prior knowledge network at STRING >= 0.5."""
    network = pd.read_csv(NETWORK_FILE, sep="\t")
    network = network.loc[network["score"] >= STRING_SCORE]
    gene_lst = pd.concat(
        (network["preferredName_A"], network["preferredName_B"]), axis=0
    ).unique()
    keep = [g for g in gene_lst if g in exp_df.index]
    print(
        f"  network restriction: {len(keep)} / {len(gene_lst)} genes "
        f"(STRING >= {STRING_SCORE})"
    )
    return exp_df.loc[keep]


def fit_pca(matrix: pd.DataFrame, n_components: int = 4) -> tuple[pd.DataFrame, PCA]:
    """Drop NaN genes, transpose, z-score per gene, fit PCA(n_components).

    `matrix` is [genes x samples]. Returns ([samples x PC], fitted PCA).
    """
    matrix = matrix.dropna(axis=0, how="any")
    n_components = min(n_components, matrix.shape[1] - 1)
    print(f"  genes used: {matrix.shape[0]}, samples: {matrix.shape[1]}")

    X = matrix.T  # samples x genes
    X_scaled = StandardScaler().fit_transform(X)
    pca = PCA(n_components=n_components)
    pcs = pca.fit_transform(X_scaled)
    df_pca = pd.DataFrame(
        pcs,
        columns=[f"PC{i+1}" for i in range(n_components)],
        index=X.index,
    )
    return df_pca, pca


def plot_4panel(
    df_pca: pd.DataFrame,
    meta: pd.DataFrame,
    pca: PCA,
    title: str,
    out_path: Path,
) -> Path:
    """3 score scatters (PC1xPC2, PC1xPC3, PC2xPC3) + scree plot."""
    df_plot = df_pca.join(meta)
    var = pca.explained_variance_ratio_ * 100

    fig, axes = plt.subplots(2, 2, figsize=(15, 12))
    axes = axes.flatten()

    pairs = [(1, 2), (1, 3), (2, 3)]
    for ax, (a, b) in zip(axes[:3], pairs):
        if f"PC{a}" not in df_plot.columns or f"PC{b}" not in df_plot.columns:
            ax.set_visible(False)
            continue
        sns.scatterplot(
            data=df_plot, x=f"PC{a}", y=f"PC{b}",
            hue="study", style="condition",
            s=110, edgecolor="black", ax=ax,
        )
        ax.set_xlabel(f"PC{a} ({var[a-1]:.1f}%)")
        ax.set_ylabel(f"PC{b} ({var[b-1]:.1f}%)")
        ax.set_title(f"PC{a} vs PC{b}")
        ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", borderaxespad=0,
                  fontsize=8)

    # scree
    ax = axes[3]
    ks = list(range(1, len(var) + 1))
    ax.bar(ks, var, color="steelblue", alpha=0.85)
    ax.plot(ks, var.cumsum(), "o-", color="firebrick", label="cumulative")
    ax.set_xticks(ks)
    ax.set_xlabel("component")
    ax.set_ylabel("variance explained (%)")
    ax.set_title("Scree")
    ax.legend()

    fig.suptitle(title, fontsize=14)
    fig.tight_layout()
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)
    return out_path


def report_variance(pca: PCA, label: str = "") -> None:
    var = pca.explained_variance_ratio_ * 100
    parts = [f"PC{i+1}={v:.2f}%" for i, v in enumerate(var)]
    print(f"  {label}variance: " + "  ".join(parts) +
          f"  (cumulative={var.sum():.2f}%)")
