#!/usr/bin/env python
"""Batch-polish the 12 method-comparison full-combo solutions in ONE process
(amortises the NORDic import). Same outputs as polish_result.py:
solution_cytoscape.sif/.xml, solution_connected.bnet, network_connected.png —
written inside each network folder. Skips dirs already polished.
"""
import os
from pathlib import Path

import pandas as pd
from NORDic.NORDic_NI.functions import solution2cytoscape
from NORDic.UTILS.utils_grn import load_grn, solution2influences, reconnect_network
from NORDic.UTILS.utils_plot import influences2graph

POD = Path("/projects/mending/Raul/Sweep_Podocyte")
PEC = Path("/projects/mending/Raul/Sweep_PEC")
PODC = "GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.05_maxcl3_seed123456"
PECC = "PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.05_maxcl3_seed123456"
NETS = ["rawFDR005", "combatseq", "uqcombat"]


def dirs():
    for cell, base, combo in (("pod", POD, PODC), ("pec", PEC, PECC)):
        for method in ("bgcell", "nan"):
            for net in NETS:
                d = base / f"{cell}_methodcmp_{method}_{net}_signfix" / combo
                if (d / "solution.bnet").exists():
                    yield d


def polish(folder: Path):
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
    todo = list(dirs())
    print(f"{len(todo)} solutions to polish")
    for i, d in enumerate(todo, 1):
        tag = "/".join(d.parts[-2:])
        if (d / "network_connected.png").exists() and (d / "solution_connected.bnet").exists():
            print(f"[{i}/{len(todo)}] SKIP (done) {tag}")
            continue
        print(f"[{i}/{len(todo)}] polishing {tag} ...", flush=True)
        try:
            polish(d)
            print(f"          OK {tag}", flush=True)
        except Exception as e:  # noqa: BLE001
            print(f"          FAIL {tag}: {e}", flush=True)
    print("DONE")


if __name__ == "__main__":
    main()
