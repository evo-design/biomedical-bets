#!/usr/bin/env bash
# Run the whole wild-mammal-knockouts/htra4_placentals analysis from the repository root.
#   bash analysis/wild-mammal-knockouts/htra4_placentals/run_all.sh all       # downloads (cached), compute job on SLURM, numbers.json, figure
#   bash analysis/wild-mammal-knockouts/htra4_placentals/run_all.sh figures   # numbers.json and the figure from the existing results/
# The compute steps (01_toga.py, 02_lesions.py, miniprot on 25 genomes, 03_slot.py, 04_context.py) run as one SLURM
# job (compute.sbatch, 8 cores, 48 GB, about an hour) submitted with sbatch --wait. Set BB_PYTHON to choose the
# interpreter (needs pandas and matplotlib) and MINIPROT to point at a miniprot 0.18 binary.
set -euo pipefail
stage="${1:-all}"
A=analysis/wild-mammal-knockouts/htra4_placentals
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p "${BB_DATA:-data}/logs" $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL $A/compute.sbatch > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 05_numbers.py > /dev/null && $PY 06_fig1.py)
