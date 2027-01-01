#!/usr/bin/env bash
# Run the whole lems-antigen-window analysis from the repository root.
#   bash analysis/lems-antigen-window/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/lems-antigen-window/run_all.sh figures   # numbers.json and figures from the existing results/
# Every step is light (one core, under 1 GB, about a minute for the DepMap read), so all run in the current shell.
# Set BB_SLURM=1 to send the DepMap/proteomics step through SLURM instead (sbatch --wait). Set BB_PYTHON to choose the
# interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/lems-antigen-window
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_tumours.py
    if [ "${BB_SLURM:-0}" = "1" ]; then sbatch --wait --export=ALL $A/02_lines.sbatch; else $PY $A/02_lines.py; fi
    $PY $A/03_gtex.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/04_numbers.py
$PY $A/05_fig1.py
$PY $A/06_fig2.py
