#!/usr/bin/env bash
# Run the whole cd33-siglecf-evidence analysis from the repository root.
#   bash analysis/cd33-siglecf-evidence/run_all.sh all       # downloads (cached), every step, numbers.json, figure 1
#   bash analysis/cd33-siglecf-evidence/run_all.sh figures   # numbers.json and figure 1 from the existing results/
# Step 01 reads 9 million evidence rows (about 4 GB of memory) and runs in one SLURM job submitted with sbatch --wait
# through run_step.sbatch (about 10 minutes); the other steps run in seconds on one core. Set BB_PYTHON to choose the
# interpreter (default python3; needs pandas, pyarrow, and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/cd33-siglecf-evidence
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name=bb_cd33-siglecf-evidence_compute $A/run_step.sbatch 01_impc.py > /dev/null
    $PY $A/02_records.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/03_numbers.py > /dev/null
$PY $A/04_fig1.py
