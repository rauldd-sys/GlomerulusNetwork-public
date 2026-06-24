# Promising runs (full copies) — one per cell-line / FDR / count-type / glom-strategy

Selection = largest experiment-combo that SOLVED (bin0.01, STRING0.5). Built on the
post-nan-fix CLEAN networks. Each folder is a FULL copy of the sweep result dir
(solution.bnet, solution_connected.bnet, network_connected.png, Cytoscape .sif/.xml,
GPT.csv, INFLUENCES, EDGES, experiments.csv, SOLUTIONS zip, out.log, plots).

NOTE: glom has no FDR010 (uses FDR005/FDR001) and no combatseq sweep.

| Condition | Folder | Source job |
|---|---|---|
| Pod raw FDR005 | `Podocyte_raw_FDR005/` | `GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.01_maxcl3_seed123456` |
| Pod raw FDR010 | `Podocyte_raw_FDR010/` | `GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.01_maxcl3_seed123456` |
| Pod combatseq | `Podocyte_combatseq_FDR005/` | `GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD_STRING0.5_bin0.01_maxcl3_seed123456` |
| PEC raw FDR005 | `PEC_raw_FDR005/` | `PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.01_maxcl3_seed123456` |
| PEC raw FDR010 | `PEC_raw_FDR010/` | `PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.01_maxcl3_seed123456` |
| PEC combatseq | `PEC_combatseq_FDR005/` | `PEC_EGFR_OE+PEC_TGFB1_OE_STRING0.5_bin0.01_maxcl3_seed123456` |
| Glom stratA FDR005 | `Glomerulus_stratA_VASNonly_FDR005/` | `MouseGlom_VASN_KO_STRING0.5_bin0.01_maxcl3_seed123456` |
| Glom stratA FDR001 | `Glomerulus_stratA_VASNonly_FDR001/` | `MouseGlom_VASN_KO_STRING0.5_bin0.01_maxcl3_seed123456` |
| Glom stratB FDR005 | `Glomerulus_stratB_diseasenode_FDR005/` | `GSE104066_NEPTUNE_FSGS+GSE104948_GPL22945_FSGS+GSE104948_GPL24120_FSGS+HumanGlom_FSGS+MouseGlom_VASN_KO_STRING0.5_bin0.01_maxcl3_seed123456` |
| Glom stratB FDR001 | `Glomerulus_stratB_diseasenode_FDR001/` | `GSE104066_NEPTUNE_FSGS+GSE104948_GPL22945_FSGS+GSE104948_GPL24120_FSGS+HumanGlom_FSGS+MouseGlom_VASN_KO_STRING0.5_bin0.01_maxcl3_seed123456` |
