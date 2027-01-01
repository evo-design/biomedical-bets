#!/usr/bin/env bash
# Run the whole parabiosis-chip-layout analysis from the repository root.
#   bash analysis/parabiosis-chip-layout/run_all.sh all       # downloads (cached), heavy step, numbers, figure
#   bash analysis/parabiosis-chip-layout/run_all.sh figures   # numbers.json and the figure from existing results/
# Step 2 runs through SLURM (sbatch --wait; 4 cores and 48 GB requested): chip layout, array clocks trained on the
# 4.5 GB GSE223748 beta table, RRBS measures from the 46 coverage files, and the array-RRBS comparison. The figure
# stage is light (one core, under a minute). BB_PYTHON chooses the Python interpreter (default python3; needs pandas,
# numpy, scipy, scikit-learn, statsmodels, openpyxl, and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/parabiosis-chip-layout
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    mkdir -p "${BB_DATA:-data}/logs"
    sbatch --wait $A/02_heavy.sbatch            # 01_layout, 02_array_clock, 03_rrbs, 04_compare
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 05_numbers.py > /dev/null && $PY 06_fig1.py)
