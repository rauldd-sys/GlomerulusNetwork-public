#!/bin/bash
# Reproducibly regenerate the per-cell promising-trio contrast head-to-head.
# Selects the common scorable experiments per trio and emits the comparison.
# Usage:  bash src/04_validation/run_trio_contrast.sh [--reuse]
set -e
cd "$(git rev-parse --show-toplevel 2>/dev/null || echo /projects/mending/Raul/GlomerulusNetwork)"
PY=.venv/bin/python
REUSE="$1"          # pass --reuse to skip re-validation when res.tsv already exist
CT=src/04_validation/contrast_table.py
RD=src/04_validation/results/contrast
VPOD=data/podocyte_data/validation_data/Pert_genes_val_expanded.tsv
VPEC=data/pec_data/validation_data/Pert_genes_val_PEC_expanded.tsv
M=models/promising_runs

$PY $CT --cell POD --dedup $REUSE --validation $VPOD --results-dir $RD \
  --out-prefix $RD/POD_trio --sample-count 10000 \
  --net Podocyte_combatseq_FDR005_bin0.02=$M/Podocyte_combatseq_FDR005_bin0.02/solution_connected.bnet \
  --net POD_raw_uqpooledpearson_FDR005_bin0.02=$M/POD_raw_uqpooledpearson_FDR005_bin0.02/solution_connected.bnet \
  --net Podocyte_raw_FDR005=$M/Podocyte_raw_FDR005/solution_connected.bnet

$PY $CT --cell PEC --dedup $REUSE --validation $VPEC --results-dir $RD \
  --out-prefix $RD/PEC_trio --sample-count 10000 \
  --net PEC_raw_FDR005=$M/PEC_raw_FDR005/solution_connected.bnet \
  --net PEC_rawperexp_uqpooledpearson_FDR005_bin0.05=$M/PEC_rawperexp_uqpooledpearson_FDR005_bin0.05/solution_connected.bnet \
  --net PEC_combatseq_FDR005=$M/PEC_combatseq_FDR005/solution_connected.bnet

# combined TSV (POD then PEC, single header)
OUT=src/04_validation/results/TRIO_CONTRAST_HEADTOHEAD.tsv
head -1 $RD/POD_trio.tsv > $OUT
tail -n +2 $RD/POD_trio.tsv >> $OUT
tail -n +2 $RD/PEC_trio.tsv >> $OUT
echo "=== combined -> $OUT ==="
cat $OUT
