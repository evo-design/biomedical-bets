#!/bin/bash
#SBATCH --job-name=bb_lems-antigen-window_lines
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_lems-antigen-window_lines_%j.out
# DepMap expression and CCLE proteomics for SCLC lines. Submit from the repository root (run_all.sh does this).
set -euo pipefail
PY="${BB_PYTHON:-python3}"
$PY analysis/lems-antigen-window/02_lines.py
