#!/usr/bin/env python
"""Analyze PKN network components, gene connectivity, and RVP gene coverage.

For each connected component, reports:
- Size (genes, edges)
- Which readout/validation/perturbed (RVP) genes it contains
- Per-gene in-degree and out-degree for RVP genes
- Component score: fraction of total RVP genes in that component

Usage:
    python analyze_pkn_components.py --network PKN.tsv --config podocyte
    python analyze_pkn_components.py --network PKN.tsv --config pec
    python analyze_pkn_components.py --network PKN.tsv --rvp-file genes.csv
"""

from __future__ import annotations

import argparse
import ast
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))


def load_rvp_genes(config_name: str | None, rvp_file: str | None) -> dict[str, set[str]]:
    """Load readout/validation/perturbed gene sets."""
    genes = {"perturbed": set(), "readout": set(), "validation_perturbed": set()}

    if config_name:
        mod_name = config_name if "." in config_name else f"glomerulus.configs.{config_name}"
        import importlib
        cfg = importlib.import_module(mod_name)
        genes["perturbed"] = set(getattr(cfg, "PERTURBED_GENES", []))
        genes["readout"] = set(getattr(cfg, "READOUT_GENES", []))

    if config_name == "podocyte":
        val_file = PROJECT_ROOT / "data" / "podocyte_data" / "validation_data" / "Pert_genes_val.tsv"
        rvp_file_default = PROJECT_ROOT / "data" / "podocyte_data" / "validation_data" / "pert_readout_uniq_genes.csv"
    elif config_name == "pec":
        val_file = PROJECT_ROOT / "data" / "pec_data" / "validation_data" / "Pert_genes_val_PEC.tsv"
        rvp_file_default = None
    else:
        val_file = None
        rvp_file_default = None

    if val_file and val_file.exists():
        val = pd.read_csv(val_file, sep="\t")
        for _, row in val.iterrows():
            try:
                p = ast.literal_eval(row["Perturbed"])
                genes["validation_perturbed"].update(p.keys())
            except (ValueError, SyntaxError):
                pass
            try:
                r = ast.literal_eval(row["Readouts"])
                genes["readout"].update(r.keys())
            except (ValueError, SyntaxError):
                pass

    if rvp_file:
        rvp_file_default = Path(rvp_file)
    if rvp_file_default and rvp_file_default.exists():
        df = pd.read_csv(rvp_file_default)
        col = df.columns[0]
        genes["readout"].update(df[col].tolist())

    return genes


def find_components(edges: pd.DataFrame) -> list[set[str]]:
    """Find weakly connected components via BFS."""
    A_col, B_col = edges.columns[0], edges.columns[1]
    adj: dict[str, set[str]] = defaultdict(set)
    for _, row in edges.iterrows():
        a, b = row[A_col], row[B_col]
        adj[a].add(b)
        adj[b].add(a)

    all_nodes = set(adj.keys())
    visited: set[str] = set()
    components: list[set[str]] = []

    for start in all_nodes:
        if start in visited:
            continue
        comp: set[str] = set()
        queue = [start]
        while queue:
            node = queue.pop(0)
            if node in visited:
                continue
            visited.add(node)
            comp.add(node)
            for nb in adj[node]:
                if nb not in visited:
                    queue.append(nb)
        components.append(comp)

    return sorted(components, key=len, reverse=True)


def compute_degrees(edges: pd.DataFrame, genes_of_interest: set[str]) -> dict[str, dict]:
    """Compute in-degree and out-degree for genes of interest."""
    A_col, B_col = edges.columns[0], edges.columns[1]
    in_deg: dict[str, int] = defaultdict(int)
    out_deg: dict[str, int] = defaultdict(int)

    for _, row in edges.iterrows():
        a, b = row[A_col], row[B_col]
        out_deg[a] += 1
        in_deg[b] += 1

    result = {}
    for g in genes_of_interest:
        result[g] = {"in": in_deg.get(g, 0), "out": out_deg.get(g, 0)}
    return result


def main():
    parser = argparse.ArgumentParser(description="Analyze PKN components and RVP gene coverage")
    parser.add_argument("--network", type=Path, required=True, help="Filtered PKN TSV")
    parser.add_argument("--config", type=str, default=None, help="Cell config (podocyte or pec)")
    parser.add_argument("--rvp-file", type=str, default=None, help="CSV with RVP gene list (one column)")
    parser.add_argument("--output", type=Path, default=None, help="Output TSV report")
    args = parser.parse_args()

    # Load network
    edges = pd.read_csv(args.network, sep="\t")
    A_col, B_col = edges.columns[0], edges.columns[1]
    all_genes = set(edges[A_col]) | set(edges[B_col])
    sign_dist = edges["sign"].value_counts().to_dict() if "sign" in edges.columns else {}

    # Undirected edge count
    undir = set()
    for _, row in edges.iterrows():
        a, b = row[A_col], row[B_col]
        undir.add((min(a, b), max(a, b)))

    print(f"Network: {args.network.name}")
    print(f"  Directed edges: {len(edges)}")
    print(f"  Undirected edges: {len(undir)}")
    print(f"  Genes: {len(all_genes)}")
    print(f"  Sign distribution: {sign_dist}")
    print()

    # Load RVP genes
    rvp = load_rvp_genes(args.config, args.rvp_file)
    all_rvp = rvp["perturbed"] | rvp["readout"] | rvp["validation_perturbed"]
    rvp_in_network = all_rvp & all_genes
    rvp_missing = all_rvp - all_genes

    print(f"RVP genes: {len(all_rvp)} total")
    print(f"  Training perturbed: {sorted(rvp['perturbed'])} ({len(rvp['perturbed'])})")
    print(f"  Validation perturbed: {len(rvp['validation_perturbed'])}")
    print(f"  Readout: {len(rvp['readout'])}")
    print(f"  In network: {len(rvp_in_network)} ({len(rvp_in_network)/len(all_rvp)*100:.1f}%)")
    print(f"  Missing from network: {len(rvp_missing)}")
    if rvp_missing:
        print(f"    {sorted(rvp_missing)}")
    print()

    # Find components
    components = find_components(edges)
    print(f"Connected components: {len(components)}")
    print()

    # Compute degrees for RVP genes
    degrees = compute_degrees(edges, rvp_in_network)

    # Report per component
    print(f"{'#':>3} | {'Genes':>6} | {'Edges':>6} | {'RVP':>4} | {'Score':>6} | RVP genes (in/out degree)")
    print("-" * 90)

    component_data = []
    for i, comp in enumerate(components):
        # Count edges within this component
        comp_edges = edges[edges[A_col].isin(comp) & edges[B_col].isin(comp)]
        comp_undir = set()
        for _, row in comp_edges.iterrows():
            a, b = row[A_col], row[B_col]
            comp_undir.add((min(a, b), max(a, b)))

        rvp_in_comp = rvp_in_network & comp
        score = len(rvp_in_comp) / len(all_rvp) * 100 if all_rvp else 0

        # Gene detail string
        gene_details = []
        for g in sorted(rvp_in_comp):
            d = degrees[g]
            role = []
            if g in rvp["perturbed"]:
                role.append("P")
            if g in rvp["validation_perturbed"]:
                role.append("VP")
            if g in rvp["readout"]:
                role.append("R")
            role_str = "/".join(role)
            gene_details.append(f"{g}[{role_str}]({d['in']}in/{d['out']}out)")

        detail_str = ", ".join(gene_details[:10])
        if len(gene_details) > 10:
            detail_str += f", ... +{len(gene_details)-10} more"

        print(f"{i:3d} | {len(comp):6d} | {len(comp_undir):6d} | {len(rvp_in_comp):4d} | {score:5.1f}% | {detail_str}")

        component_data.append({
            "component": i,
            "genes": len(comp),
            "undirected_edges": len(comp_undir),
            "rvp_count": len(rvp_in_comp),
            "rvp_score_pct": round(score, 1),
            "rvp_genes": ";".join(sorted(rvp_in_comp)),
        })

        if i >= 20 and len(rvp_in_comp) == 0:
            remaining = len(components) - i - 1
            if remaining > 0:
                print(f"... {remaining} more components with 0 RVP genes")
            break

    print()
    print(f"Summary: {len(rvp_in_network)}/{len(all_rvp)} RVP genes in network, "
          f"{component_data[0]['rvp_count']}/{len(all_rvp)} in largest component "
          f"({component_data[0]['rvp_score_pct']}%)")

    # RVP gene degree table
    print()
    print("=== RVP Gene Degree Table ===")
    print(f"{'Gene':>15} | {'Role':>6} | {'In':>4} | {'Out':>4} | {'Total':>5} | {'Component':>9}")
    print("-" * 55)
    for g in sorted(rvp_in_network):
        d = degrees[g]
        role = []
        if g in rvp["perturbed"]:
            role.append("P")
        if g in rvp["validation_perturbed"]:
            role.append("VP")
        if g in rvp["readout"]:
            role.append("R")
        # Find component
        comp_idx = "?"
        for ci, comp in enumerate(components):
            if g in comp:
                comp_idx = str(ci)
                break
        print(f"{g:>15} | {'/'.join(role):>6} | {d['in']:4d} | {d['out']:4d} | {d['in']+d['out']:5d} | {comp_idx:>9}")

    if args.output:
        pd.DataFrame(component_data).to_csv(args.output, sep="\t", index=False)
        print(f"\nSaved component report to {args.output}")


if __name__ == "__main__":
    main()
