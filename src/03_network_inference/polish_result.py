import os
import sys
import pandas as pd
from NORDic.NORDic_NI.functions import solution2cytoscape
from NORDic.UTILS.utils_grn import load_grn, solution2influences, reconnect_network
from NORDic.UTILS.utils_plot import influences2graph
try:
    from IPython.core.display import Image  # notebook-only; optional in CLI
except Exception:  # noqa: BLE001
    Image = None

# file_folder may be passed as argv[1] (CLI batch use); falls back to the default.
_DEFAULT = "/projects/mending/Raul/Sweep_Podocyte/combatseq_perexp_allzero_limit100/GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.025_maxcl3_seed123456/"
file_folder = (sys.argv[1].rstrip("/") + "/") if len(sys.argv) > 1 else _DEFAULT
# chdir into the result folder so any graphviz/temp files stay isolated per job.
os.chdir(file_folder)
solution = load_grn(file_folder + "solution.bnet")
solution2cytoscape(solution, file_folder + "solution_cytoscape")
if not os.path.exists(file_folder + "solution_connected.bnet"):
    network_fname = reconnect_network(
        file_folder + "solution.bnet"
    )  ## creates the "solution_connected.bnet" file
network_fname = file_folder + "solution_connected.bnet"
with open(network_fname, "r") as f:
    network_connected = pd.DataFrame(
        {
            "Solution": dict(
                [
                    ["_".join(g.split("-")) for g in x.split(", ")]
                    for x in f.read().split("\n")
                    if (len(x) > 0)
                ]
            )
        }
    )
influences_connected = solution2influences(network_connected["Solution"])
influences2graph(
    influences_connected,
    file_folder + "network_connected",
    optional=False,
    compile2png=True,
    engine=["sfdp", "dot"][0],
)

if Image is not None:
    Image(filename=file_folder + "network_connected.png")
print(f"polished: {file_folder} -> solution_cytoscape.sif/.xml, solution_connected.bnet, network_connected.png")
