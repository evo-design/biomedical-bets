#!/usr/bin/env bash
# Run the whole ceruloplasmin-ear-cartilage analysis from the repository root.
#   bash analysis/ceruloplasmin-ear-cartilage/run_all.sh all       # downloads (cached), compute steps, numbers.json, figures
#   bash analysis/ceruloplasmin-ear-cartilage/run_all.sh figures   # numbers.json and the figures from the existing results/
# Steps 01 to 05 run in one SLURM job (2 to 4 minutes from cached inputs, peak memory under 3 GB), submitted with sbatch --wait
# through run_step.sbatch. Without SLURM, run the steps directly: (cd analysis/ceruloplasmin-ear-cartilage && python3 01_...).
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/ceruloplasmin-ear-cartilage
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL $A/run_step.sbatch \
      01_rabbit_mouse_ear.py 02_spiny_mouse_ear_cells.py 03_day15_ear_cells.py 04_protein.py 05_bulk_rna.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 06_numbers.py > /dev/null && $PY 07_fig1.py && $PY 08_fig2.py)
