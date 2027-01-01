#!/usr/bin/env bash
# Run the whole 22q11-blood-score analysis from the repository root.
#   bash analysis/22q11-blood-score/run_all.sh all       # downloads (cached), every step, numbers.json, figures 1 and 2
#   bash analysis/22q11-blood-score/run_all.sh figures   # numbers.json and both figures from the existing results/
# Steps 01 to 04 run in one SLURM job (about 5 minutes, 2 CPUs, under 6 GB used of 16 GB requested), submitted with sbatch --wait through
# run_step.sbatch. Set BB_PYTHON to choose the interpreter (default python3); it needs numpy, pandas, pyarrow,
# openpyxl, scipy and matplotlib. BB_SBATCH_ARGS passes extra sbatch options.
set -euo pipefail
stage="${1:-all}"
A=analysis/22q11-blood-score
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name=bb_22q11-blood-score_compute ${BB_SBATCH_ARGS:-} $A/run_step.sbatch \
      01_process.py 02_scan.py 03_carriers.py 04_inflamed.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py > /dev/null
$PY $A/06_fig1.py
$PY $A/07_fig2.py
