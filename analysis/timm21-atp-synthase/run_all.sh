#!/usr/bin/env bash
# Run the whole timm21-atp-synthase analysis from the repository root.
#   bash analysis/timm21-atp-synthase/run_all.sh all       # downloads (cached), extraction and analysis, numbers, figures
#   bash analysis/timm21-atp-synthase/run_all.sh figures   # numbers.json and figures from the existing results/
# The extraction and analysis (01_extract.py, 02_analysis.py; one core, under 2 GB, a few minutes) run as one SLURM
# job with sbatch --wait. Set BB_COMPUTE=local to run them in the current shell instead. Set BB_PYTHON to choose the
# interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/timm21-atp-synthase
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    if [ "${BB_COMPUTE:-slurm}" = "local" ]; then
      $PY $A/01_extract.py
      $PY $A/02_analysis.py
    else
      sbatch --wait --export=ALL $A/01_compute.sbatch all
    fi
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/03_numbers.py
$PY $A/04_fig1.py
$PY $A/05_fig2.py
