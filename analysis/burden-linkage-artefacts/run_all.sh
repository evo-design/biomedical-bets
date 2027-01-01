#!/usr/bin/env bash
# Run the whole burden-linkage-artefacts analysis from the repository root.
#   bash analysis/burden-linkage-artefacts/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/burden-linkage-artefacts/run_all.sh figures   # numbers.json and figures from the existing results/
# Every step runs on one core with less than 2 GB of memory (step 1 streams the 360 MB FinnGen burden file in about
# three minutes), so there are no SLURM steps. Set BB_PYTHON to choose the interpreter (default python3) and BB_TABIX
# for the tabix binary used by fetch_data.sh.
set -euo pipefail
stage="${1:-all}"
A=analysis/burden-linkage-artefacts
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
cd "$A/../.."
case "$stage" in
  all)
    bash $A/fetch_data.sh
    mkdir -p $A/results
    (cd $A && $PY 01_lof_rows.py)
    (cd $A && $PY 02_locus.py)
    (cd $A && $PY 03_replication.py)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 04_numbers.py)
(cd $A && $PY 05_fig1.py)
(cd $A && $PY 06_fig2.py)
