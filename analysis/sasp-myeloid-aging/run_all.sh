#!/usr/bin/env bash
# Run the whole sasp-myeloid-aging analysis from the repository root.
#   bash analysis/sasp-myeloid-aging/run_all.sh all       # downloads (cached), steps 01-03 in one SLURM job, numbers, figure
#   bash analysis/sasp-myeloid-aging/run_all.sh figures   # numbers.json and the figure from the existing results/
# Steps 01-03 read the 1.6 GB GTEx TPM file and the 10 GB Tabula Sapiens file (step 03 uses the gene shares of step
# 02; a few minutes on a compute node, under 10 GB of memory), so they run in one SLURM job (sbatch --wait); set
# BB_LOCAL=1 to run them in this shell instead. Steps 04-05 are light. Set BB_PYTHON to choose the interpreter
# (default python3) and BB_JOB_NAME to rename the SLURM job.
set -euo pipefail
stage="${1:-all}"
A=analysis/sasp-myeloid-aging
PY="${BB_PYTHON:-python3}"
STEPS="01_gtex_extract.py 02_tabula_sapiens.py 03_gtex_attenuation.py"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    if [ "${BB_LOCAL:-0}" = "1" ]; then
      for s in $STEPS; do $PY -u $A/$s; done
    else
      mkdir -p data/logs
      sbatch --wait --job-name="${BB_JOB_NAME:-bb_sasp-myeloid-aging_all}" $A/run_step.sbatch $STEPS
    fi
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/04_numbers.py
$PY $A/05_fig1.py
