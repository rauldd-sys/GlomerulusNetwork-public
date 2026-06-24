#!/usr/bin/env python
"""extract_bnet_genes.py — unique gene (node) names from connected solutions.

A bnet defines one node per `GENE, rule` line; the node set is the network's gene set
(rule regulators are a subset of defined nodes). For each solution_connected.bnet under
models/, writes the sorted unique gene names (one per line) to
gene_list_solution_connected.txt in the SAME model folder.

  extract_bnet_genes.py                  # every solution_connected.bnet under models/
  extract_bnet_genes.py <bnet> [out]     # a single file
"""
import sys, glob, os

ROOT = "/projects/mending/Raul/GlomerulusNetwork"
OUT_NAME = "gene_list_solution_connected.txt"


def genes_of(bnet):
    g = set()
    with open(bnet) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#") or "," not in line:
                continue
            g.add(line.split(",", 1)[0].strip())
    return sorted(g)


def write(bnet, out=None):
    g = genes_of(bnet)
    out = out or os.path.join(os.path.dirname(bnet), OUT_NAME)
    with open(out, "w") as fh:
        fh.write("\n".join(g) + "\n")
    return out, len(g)


def main():
    if len(sys.argv) >= 2 and sys.argv[1].endswith(".bnet"):
        out, n = write(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
        print(f"{n} genes -> {out}")
        return
    files = sorted(glob.glob(f"{ROOT}/models/**/solution_connected.bnet", recursive=True))
    for f in files:
        out, n = write(f)
        print(f"  {n:5d} genes  {os.path.relpath(os.path.dirname(f), ROOT)}/{OUT_NAME}")
    print(f"done: {len(files)} connected solutions -> {OUT_NAME} in each model folder")


if __name__ == "__main__":
    main()
