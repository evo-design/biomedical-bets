#!/usr/bin/env bash
# Run the whole ackr3-mouse-brain-vessels analysis from the repository root.
#   bash analysis/ackr3-mouse-brain-vessels/run_all.sh all       # downloads (cached), compute steps, numbers, figures
#   bash analysis/ackr3-mouse-brain-vessels/run_all.sh figures   # numbers.json and figures from the existing results/
# Steps 01 to 05 run in one SLURM job (about 5 minutes, under 4 GB), submitted with sbatch --wait through
# run_step.sbatch. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/ackr3-mouse-brain-vessels
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name=bb_ackr3-mouse-brain-vessels_compute $A/run_step.sbatch \
      01_proteome_lcm.py 02_sorted_ec.py 03_atlases.py 04_ms_lesions.py 05_mouse_proteome.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/06_numbers.py > /dev/null
$PY $A/07_fig1.py
