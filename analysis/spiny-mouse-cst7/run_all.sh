#!/usr/bin/env bash
# Run the whole spiny-mouse-cst7 analysis from the repository root.
#   bash analysis/spiny-mouse-cst7/run_all.sh all       # downloads (cached), compute job on SLURM, numbers.json, figure
#   bash analysis/spiny-mouse-cst7/run_all.sh figures   # numbers.json and figure from the existing results/
# The compute steps (01_toga.py, miniprot on 17 genomes, 03_loci.py, 04_refseq.py) run as one SLURM job
# (02_compute.sbatch, 8 cores, 48 GB, about 30 minutes) submitted with sbatch --wait. Set BB_PYTHON to choose the
# interpreter (needs pandas, matplotlib, and Biopython) and MINIPROT to point at a miniprot 0.18 binary.
set -euo pipefail
stage="${1:-all}"
A=analysis/spiny-mouse-cst7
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
(cd $A && $PY 05_numbers.py > /dev/null && $PY 06_fig1.py)
