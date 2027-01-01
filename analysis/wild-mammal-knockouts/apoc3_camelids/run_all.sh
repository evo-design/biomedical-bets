#!/usr/bin/env bash
# Run the whole wild-mammal-knockouts/apoc3_camelids analysis from the repository root.
#   bash analysis/wild-mammal-knockouts/apoc3_camelids/run_all.sh all       # downloads (cached), compute steps, numbers.json, figure 1
#   bash analysis/wild-mammal-knockouts/apoc3_camelids/run_all.sh figures   # numbers.json and figure 1 from the existing results/
# Steps 01 to 04 run in one SLURM job (about 15 minutes, 1 core, under 2 GB), submitted with sbatch --wait through
# run_step.sbatch. Set BB_PYTHON to choose the interpreter (default python3) and MINIPROT to a miniprot binary.
set -euo pipefail
stage="${1:-all}"
A=analysis/wild-mammal-knockouts/apoc3_camelids
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name=bb_wmk_apoc3_camelids_compute $A/run_step.sbatch \
      01_toga.py 02_genomes.py 03_rnaseq.py 04_refseq.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py > /dev/null
$PY $A/06_fig1.py
