#!/bin/bash
# Full reproduction: analysis (results/), then tables (tables/) and figures (figures/). About 15 minutes on 4 cores.
# Usage: bash run_all.sh        then: python scripts/check_results.py   (compares results/ with expected/)
# Authors: Neshatul Haque <nehaque@mcw.edu>, <neshatulhaque@gmail.com>
set -euo pipefail
cd "$(dirname "$0")"
bash run_analysis.sh
bash run_tables_figures.sh
