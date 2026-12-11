#!/bin/bash
# Make Tables 1-5 and every figure from results/ (about 5 minutes; the two structure figures call PyMOL only when
# their renders are missing from figures/pymol/).
# Usage: bash run_tables_figures.sh
# Authors: Neshatul Haque <nehaque@mcw.edu>, <neshatulhaque@gmail.com>
set -euo pipefail
cd "$(dirname "$0")/scripts"
export PYTHONDONTWRITEBYTECODE=1
PY=${PYTHON:-python}
for s in ${ONLY:-table1_blocks table2_block_tests table3_modes table4_surfaces table5_surface_modes \
         fig01_variant_map fig02_design fig03_block_enrichment fig04_descriptor_volcano fig05_family_scores_modes \
         fig06_group_enrichment fig07_group_family_shifts fig08_state_contrast fig09_P_mode_map fig10_sequence_map \
         fig11_candidates figS1_state_views figS2_descriptor_volcano_labeled figS3_sensitivity}; do
  echo "== $s"; $PY $s.py
done
echo "[tables and figures done]"
