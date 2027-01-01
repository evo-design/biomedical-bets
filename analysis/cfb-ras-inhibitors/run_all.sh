#!/usr/bin/env bash
# Run the whole cfb-ras-inhibitors analysis from the repository root.
#   bash analysis/cfb-ras-inhibitors/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/cfb-ras-inhibitors/run_all.sh figures   # numbers.json and figures from the existing results/
# The compute steps (01 to 04) run in one SLURM job submitted with sbatch --wait. Set BB_PYTHON to choose the
# interpreter (default python3) and BB_JOB_NAME to name the SLURM job (default bb_cfb-ras-inhibitors_compute).
set -euo pipefail
stage="${1:-all}"
A=analysis/cfb-ras-inhibitors
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL --job-name="${BB_JOB_NAME:-bb_cfb-ras-inhibitors_compute}" $A/01_compute.sbatch   # Tahoe streaming (cached after the first run), Tahoe, GEO, MIX-Seq
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py
$PY $A/06_fig1.py
$PY $A/07_fig2.py
