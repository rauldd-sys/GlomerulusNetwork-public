#!/usr/bin/env python
"""run_all_contrasts.py — re-run all contrasts off the NEW matrix validations.

Uses each model's matrix connected/folded MaBoSS validation
(<model>/validation/connected/folded/res_maboss.tsv) as the canonical basis and
computes, per cell:
  * GENERAL contrast  -- common scorable across ALL networks in the cell (the "/6").
  * TRIO contrast     -- top-3 promising networks head-to-head.
via contrast_table.py (--reuse). Then prints all four and the combined trio.
"""
import os, shutil, subprocess
import pandas as pd

ROOT = "/projects/mending/Raul/GlomerulusNetwork"
PY = f"{ROOT}/.venv/bin/python"
CT = f"{ROOT}/src/04_validation/contrast_table.py"
RD = f"{ROOT}/src/04_validation/results/contrast"
M = f"{ROOT}/models/promising_runs"
VPOD = f"{ROOT}/data/podocyte_data/validation_data/Pert_genes_val_expanded.tsv"
VPEC = f"{ROOT}/data/pec_data/validation_data/Pert_genes_val_PEC_expanded.tsv"

PEC_ALL = ["PEC_combatseq_FDR005", "PEC_raw_FDR005", "PEC_raw_FDR010",
           "PEC_rawperexp_uqpooledpearson_FDR005_bin0.05",
           "PEC_uqcombat_pearson_FDR005_bin0.03", "PEC_uqcombat_pooled_pearson_FDR005_bin0.03"]
POD_ALL = ["POD_combatseq_uqpooledpearson_FDR005_bin0.04", "POD_raw_uqpooledpearson_FDR005_bin0.02",
           "POD_uqcombat_pooled_pearson_FDR005_bin0.02", "POD_uqcombat_pooled_pearson_FDR005_bin0.05",
           "Podocyte_combatseq_FDR005", "Podocyte_combatseq_FDR005_bin0.02",
           "Podocyte_raw_FDR005", "Podocyte_raw_FDR010"]
PEC_TRIO = ["PEC_raw_FDR005", "PEC_rawperexp_uqpooledpearson_FDR005_bin0.05", "PEC_combatseq_FDR005"]
POD_TRIO = ["Podocyte_combatseq_FDR005_bin0.02", "POD_raw_uqpooledpearson_FDR005_bin0.02",
            "Podocyte_raw_FDR005"]


def main():
    os.makedirs(RD, exist_ok=True)
    # stage the matrix connected/folded MaBoSS res as the reusable per-network res
    for m in PEC_ALL + POD_ALL:
        src = f"{M}/{m}/validation/connected/folded/res_maboss.tsv"
        shutil.copy(src, f"{RD}/{m}_res.tsv")

    def run(cell, mods, vtsv, prefix):
        cmd = [PY, CT, "--cell", cell, "--dedup", "--reuse", "--validation", vtsv,
               "--results-dir", RD, "--out-prefix", f"{RD}/{prefix}"]
        for m in mods:
            cmd += ["--net", f"{m}={M}/{m}/solution_connected.bnet"]
        subprocess.run(cmd, check=True)

    run("PEC", PEC_ALL, VPEC, "PEC_general")
    run("POD", POD_ALL, VPOD, "POD_general")
    run("PEC", PEC_TRIO, VPEC, "PEC_trio")
    run("POD", POD_TRIO, VPOD, "POD_trio")

    for tag in ("PEC_general", "POD_general", "PEC_trio", "POD_trio"):
        print(f"\n===== {tag} =====")
        print(pd.read_csv(f"{RD}/{tag}.tsv", sep="\t").to_string(index=False))


if __name__ == "__main__":
    main()
