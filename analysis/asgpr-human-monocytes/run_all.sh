#!/usr/bin/env bash
# Run the whole asgpr-human-monocytes analysis from the repository root.
#   bash analysis/asgpr-human-monocytes/run_all.sh all       # downloads (cached), SLURM compute, numbers, figure
#   bash analysis/asgpr-human-monocytes/run_all.sh figures   # numbers.json and figure 1 from the existing results/
# Steps 01 to 03 run in one SLURM job (sbatch --wait; 64 GB). 01 and 02 build donor x cell-type pseudobulk files under
# ${BB_DATA:-data}/asgpr-human-monocytes/pb/ (about 13 minutes for the four datasets) and skip datasets already built;
# 03 takes about 3 minutes.
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/asgpr-human-monocytes
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL --job-name=bb_asgpr-human-monocytes_compute $A/run_step.sbatch \
      01_pseudobulk.py 02_hao.py 03_tables.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/04_numbers.py > /dev/null
$PY $A/05_fig1.py
