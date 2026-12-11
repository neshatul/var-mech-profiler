#!/bin/bash
# Run the four analysis steps in order (about 10 minutes, 4 cores, 8 GB). Outputs go to results/.
# Usage: bash run_analysis.sh            (from the package root; Python environment as in requirements.txt)
# Authors: Neshatul Haque <nehaque@mcw.edu>, <neshatulhaque@gmail.com>
set -euo pipefail
cd "$(dirname "$0")/scripts"
export PYTHONDONTWRITEBYTECODE=1
PY=${PYTHON:-python}
$PY a1_reference.py
$PY a2_enrichment.py
$PY a3_sensitivity.py
$PY a4_modes.py
echo "[analysis done]"
