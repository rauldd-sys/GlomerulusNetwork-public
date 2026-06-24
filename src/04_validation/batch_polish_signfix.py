#!/usr/bin/env python
"""Batch-polish the selected signfix solutions (one per PKN×binmode combination)
in ONE process (amortises the NORDic import). Same outputs as batch_polish_methodcmp:
solution_cytoscape.sif/.xml, solution_connected.bnet, network_connected.png —
written INSIDE each model folder. Skips dirs already polished.

Reads the selection manifest SELECTED_<cell>.tsv (from select_signfix_solutions.py).

  /workspaces/biocomp/duran/venvs/nordic/bin/python batch_polish_signfix.py --cell pec
"""
import argparse
import os
from pathlib import Path

import pandas as pd
from NORDic.NORDic_NI.functions import solution2cytoscape
from NORDic.UTILS.utils_grn import load_grn, solution2influences, reconnect_network
from NORDic.UTILS.utils_plot import influences2graph

SWEEP_ROOT = {"pod": Path("/projects/mending/Raul/Sweep_Podocyte"),
              "pec": Path("/projects/mending/Raul/Sweep_PEC")}


def polish(folder: Path):
    """Identical to batch_polish_methodcmp.polish: cytoscape + connected bnet + png."""
    folder = str(folder).rstrip("/") + "/"
    os.chdir(folder)
    solution = load_grn(folder + "solution.bnet")
    solution2cytoscape(solution, folder + "solution_cytoscape")
    if not os.path.exists(folder + "solution_connected.bnet"):
        reconnect_network(folder + "solution.bnet")  # writes solution_connected.bnet
    with open(folder + "solution_connected.bnet") as f:
        net = pd.DataFrame({"Solution": dict(
            [["_".join(g.split("-")) for g in x.split(", ")]
             for x in f.read().split("\n") if len(x) > 0])})
    influences2graph(solution2influences(net["Solution"]),
                     folder + "network_connected", optional=False,
                     compile2png=True, engine="sfdp")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cell", choices=["pod", "pec"], required=True)
    args = ap.parse_args()
    manifest = SWEEP_ROOT[args.cell] / "signfix_matrix" / f"SELECTED_{args.cell}.tsv"
    sel = pd.read_csv(manifest, sep="\t")
    todo = [Path(p) for p in sel["model_dir"]]
    print(f"{len(todo)} selected solutions to polish ({args.cell})")
    ok = fail = skip = 0
    for i, d in enumerate(todo, 1):
        tag = "/".join(d.parts[-2:])
        if (d / "network_connected.png").exists() and (d / "solution_connected.bnet").exists():
            skip += 1
            print(f"[{i}/{len(todo)}] SKIP (done) {tag}")
            continue
        print(f"[{i}/{len(todo)}] polishing {tag} ...", flush=True)
        try:
            polish(d)
            ok += 1
            print(f"          OK {tag}", flush=True)
        except Exception as e:  # noqa: BLE001
            fail += 1
            print(f"          FAIL {tag}: {e}", flush=True)
    print(f"DONE  ok={ok} skip={skip} fail={fail}")


if __name__ == "__main__":
    main()
