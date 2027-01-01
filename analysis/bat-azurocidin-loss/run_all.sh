#!/usr/bin/env bash
# Run the whole bat-azurocidin-loss analysis from the repository root.
#   bash analysis/bat-azurocidin-loss/run_all.sh all       # downloads (cached), compute job on SLURM, numbers.json, figure
#   bash analysis/bat-azurocidin-loss/run_all.sh figures   # numbers.json and figure from the existing results/
# The compute steps (01_toga.py, miniprot on 32 genomes, 03_locus.py with tblastn) run as one SLURM job
# (02_compute.sbatch, 8 cores, 48 GB, about 45 minutes) submitted with sbatch --wait. Set BB_PYTHON to choose the
# interpreter (needs pandas and matplotlib; tblastn from BLAST+ is taken from the interpreter's bin directory or PATH)
# and MINIPROT to point at a miniprot 0.18 binary.
set -euo pipefail
stage="${1:-all}"
A=analysis/bat-azurocidin-loss
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p "${BB_DATA:-data}/logs"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL $A/02_compute.sbatch
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 04_numbers.py > /dev/null && $PY 05_fig1.py)
