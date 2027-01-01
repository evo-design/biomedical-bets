#!/usr/bin/env bash
# Run the whole wild-mammal-knockouts/folr2_spiny analysis from the repository root.
#   bash analysis/wild-mammal-knockouts/folr2_spiny/run_all.sh all       # downloads (cached), step 01 through SLURM, parsing, numbers, figure
#   bash analysis/wild-mammal-knockouts/folr2_spiny/run_all.sh figures   # numbers.json and the figure from the existing results/
# Step 01 (miniprot on 15 genomes) is submitted with sbatch --wait (16 cores, 48 GB, about 15 minutes). Without SLURM,
# run its body directly: bash analysis/wild-mammal-knockouts/folr2_spiny/01_miniprot.sbatch (with SLURM_SUBMIT_DIR set to the repository root).
# Needs miniprot 0.18 on PATH (or MINIPROT set to its path). Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/wild-mammal-knockouts/folr2_spiny
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL $A/01_miniprot.sbatch
    (cd $A && $PY 02_lesions.py && $PY 03_toga.py && $PY 04_refseq.py)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 05_numbers.py && $PY 06_fig1.py)
