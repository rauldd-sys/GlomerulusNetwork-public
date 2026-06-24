"""Compare prior-knowledge network variants side-by-side.

Loads the 6 PKN tsv variants under data/podocyte_data/, computes per-PKN
summary stats + pairwise edge-set overlap + perturbed-gene coverage.

Prints a markdown summary to stdout; writes CSVs to
data/podocyte_data/pkn_comparison/.

Run:
    PYTHONPATH=$(pwd)/nordic-pkg/src .venv/bin/python \
        GlomerulusNetwork/src/01_prior_network/compare_pkns.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from NORDic.UTILS.utils_grn import get_weakly_connected  # type: ignore

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = PROJECT_ROOT / "data" / "podocyte_data"
OUT_DIR = DATA_DIR / "pkn_comparison"

VARIANTS: dict[str, Path] = {
    "base":              DATA_DIR / "network_w_pert.tsv",
    "string_enriched":   DATA_DIR / "network_pkn_w_podocyte_genesets.tsv",
    "total_0.077":       DATA_DIR / "filtered_network_total_0.077.tsv",
    "total_0.1":         DATA_DIR / "filtered_network_total_0.1.tsv",
    "perexp_med_0.077":  DATA_DIR / "filtered_network_PEREXP_median_0.077.tsv",
    "combatseq_0.077":   DATA_DIR / "filtered_network_combatseq_total_0.077.tsv",
}

PERTURBED_GENES = ["VASN", "LATS2", "RARRES1", "GPR124"]


def load_pkn(path: Path) -> pd.DataFrame:
    """Load a PKN TSV. Tolerates either a leading pandas index col or a clean
    header starting with `preferredName_A`."""
    df = pd.read_csv(path, sep="\t")
    # filtered_network_PEREXP_median_0.077.tsv was written with the row index
    # (an unnamed first column). Detect and drop.
    if df.columns[0].startswith("Unnamed"):
        df = df.drop(columns=df.columns[0])
    return df


def edge_set_undirected(df: pd.DataFrame) -> set[frozenset]:
    return {
        frozenset((a, b))
        for a, b in zip(df["preferredName_A"], df["preferredName_B"])
        if a != b  # ignore self-loops in jaccard
    }


def gene_set(df: pd.DataFrame) -> set[str]:
    return set(df["preferredName_A"]).union(df["preferredName_B"])


def summarize(name: str, df: pd.DataFrame) -> dict:
    edges = edge_set_undirected(df)
    genes = gene_set(df)
    sign_counts = df["sign"].value_counts().to_dict() if "sign" in df.columns else {}
    if "score" in df.columns:
        s = pd.to_numeric(df["score"], errors="coerce").dropna()
        qs = {f"score_p{int(q * 100)}": float(s.quantile(q)) for q in [0.1, 0.5, 0.9]}
        qs["score_max"] = float(s.max()) if len(s) else float("nan")
    else:
        qs = {"score_p10": float("nan"), "score_p50": float("nan"),
              "score_p90": float("nan"), "score_max": float("nan")}

    # Weakly-connected components via NORDic's helper. It expects a score column
    # — we pass "score" if present, else fall back to a dummy constant.
    gene_lst = sorted(genes)
    score_col = "score" if "score" in df.columns else None
    if score_col is None:
        df = df.assign(score=1.0)
        score_col = "score"
    try:
        comps = get_weakly_connected(
            df, gene_lst,
            index_col="preferredName_A",
            column_col="preferredName_B",
            score_col=score_col,
        )
        n_components = len(comps)
        largest = max((len(c) for c in comps), default=0)
    except Exception as exc:  # noqa: BLE001
        print(f"  WARN: {name}: get_weakly_connected failed: {exc}")
        n_components = -1
        largest = -1

    return {
        "n_rows":              int(len(df)),
        "n_unique_undirected": int(len(edges)),
        "n_genes":             int(len(genes)),
        "sign_+1":             int(sign_counts.get(1, 0)),
        "sign_-1":             int(sign_counts.get(-1, 0)),
        "sign_2":              int(sign_counts.get(2, 0)),
        **qs,
        "n_components":        int(n_components),
        "largest_component":   int(largest),
    }


def perturbed_coverage(df: pd.DataFrame, gene: str) -> dict:
    in_a = df["preferredName_A"] == gene
    in_b = df["preferredName_B"] == gene
    incident = df[in_a | in_b]
    if len(incident) == 0:
        return {
            "present": False, "degree": 0, "n_neighbors_unique": 0,
            "n_act": 0, "n_inh": 0, "n_ambig": 0,
        }
    neighbors = set(incident.loc[in_a, "preferredName_B"]).union(
        incident.loc[in_b, "preferredName_A"]
    )
    sign_counts = incident["sign"].value_counts().to_dict() if "sign" in incident.columns else {}
    return {
        "present":             True,
        "degree":              int(len(incident)),
        "n_neighbors_unique":  int(len(neighbors)),
        "n_act":               int(sign_counts.get(1, 0)),
        "n_inh":               int(sign_counts.get(-1, 0)),
        "n_ambig":             int(sign_counts.get(2, 0)),
    }


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # Load + summary
    loaded: dict[str, pd.DataFrame] = {}
    summaries: dict[str, dict] = {}
    print("\n=== Loading PKN variants ===")
    for name, path in VARIANTS.items():
        if not path.exists():
            print(f"  SKIP {name}: missing {path}")
            continue
        df = load_pkn(path)
        loaded[name] = df
        print(f"  {name:<22s}  {len(df):>6d} rows  ({path.name})")
        summaries[name] = summarize(name, df)

    # Per-PKN summary table
    print("\n=== Per-PKN summary ===")
    summary_df = pd.DataFrame(summaries).T
    print(summary_df.to_string())
    summary_df.to_csv(OUT_DIR / "per_pkn_summary.csv")

    # Pairwise edge-set overlap
    print("\n=== Pairwise edge overlap (Jaccard) ===")
    names = list(loaded.keys())
    edge_sets = {n: edge_set_undirected(d) for n, d in loaded.items()}
    pairs = []
    j_matrix = pd.DataFrame(index=names, columns=names, dtype=float)
    for a in names:
        for b in names:
            sa, sb = edge_sets[a], edge_sets[b]
            inter = len(sa & sb)
            uni = len(sa | sb)
            jac = inter / uni if uni > 0 else float("nan")
            j_matrix.loc[a, b] = jac
            if a < b:
                pairs.append({
                    "pkn_a": a, "pkn_b": b,
                    "n_a": len(sa), "n_b": len(sb),
                    "n_intersection": inter,
                    "n_union": uni,
                    "jaccard": jac,
                })
    print(j_matrix.round(3).to_string())
    pd.DataFrame(pairs).to_csv(OUT_DIR / "pairwise_overlap.csv", index=False)

    # Perturbed-gene coverage
    print("\n=== Perturbed-gene coverage (degree per variant) ===")
    cov_rows = []
    for name, df in loaded.items():
        for gene in PERTURBED_GENES:
            cov_rows.append({"pkn": name, "gene": gene, **perturbed_coverage(df, gene)})
    cov_df = pd.DataFrame(cov_rows)
    cov_df.to_csv(OUT_DIR / "perturbed_gene_coverage.csv", index=False)
    # Compact gene × variant degree table
    degree_table = cov_df.pivot(index="gene", columns="pkn", values="degree")
    degree_table = degree_table.reindex(index=PERTURBED_GENES, columns=names)
    print(degree_table.to_string())

    print(f"\nWrote 3 CSVs to {OUT_DIR}/")


if __name__ == "__main__":
    main()
