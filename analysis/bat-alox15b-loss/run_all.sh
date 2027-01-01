#!/usr/bin/env bash
# Run the whole bat-alox15b-loss analysis from the repository root.
#   bash analysis/bat-alox15b-loss/run_all.sh all       # downloads (cached), compute job on SLURM, numbers.json, figures
#   bash analysis/bat-alox15b-loss/run_all.sh figures   # numbers.json and figures from the existing results/
# The compute steps (01_toga.py, 02_lesions.py, miniprot on 17 genomes, 04_slot.py) run as one SLURM job
# (03_compute.sbatch, 8 cores, 48 GB, about 45 minutes) submitted with sbatch --wait. Set BB_PYTHON to choose the
# interpreter (needs pandas and matplotlib) and MINIPROT to point at a miniprot 0.18 binary (default: miniprot on PATH).
set -euo pipefail
stage="${1:-all}"
A=analysis/bat-alox15b-loss
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p "${BB_DATA:-data}/logs"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL $A/03_compute.sbatch
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 05_numbers.py > /dev/null && $PY 06_fig1.py)
