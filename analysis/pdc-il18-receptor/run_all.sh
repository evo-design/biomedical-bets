#!/usr/bin/env bash
# Run the whole pdc-il18-receptor analysis from the repository root.
#   bash analysis/pdc-il18-receptor/run_all.sh all       # downloads (cached), compute steps, numbers.json, figure 1
#   bash analysis/pdc-il18-receptor/run_all.sh figures   # numbers.json and figure 1 from the existing results/
# Steps 01 to 04 run in one SLURM job (about 10 minutes, 2 CPUs, under 24 GB), submitted with sbatch --wait through
# run_step.sbatch (job name bb_pdc-il18-receptor_compute, or BB_JOB_NAME if set). Set BB_PYTHON to choose the
# interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/pdc-il18-receptor
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name="${BB_JOB_NAME:-bb_pdc-il18-receptor_compute}" $A/run_step.sbatch \
      01_orthologs.py 02_bulk.py 03_hao.py 04_cellxgene.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py > /dev/null
$PY $A/06_fig1.py
