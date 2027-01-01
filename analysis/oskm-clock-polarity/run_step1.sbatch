#!/bin/bash
#SBATCH --job-name=bb_oskm-clock-polarity_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=03:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_oskm-clock-polarity_compute_%j.log
# Heavy steps of analysis/oskm-clock-polarity: reading the Hannum blood arrays (1.2 GB compressed) twice, the
# GSE165179 matrix, and the dermis series matrix; clocks with nested cross-validation; background correction.
# About 10-15 minutes. Submitted by run_all.sh with sbatch --wait from the repository root.
set -euo pipefail
PY="${BB_PYTHON:-python3}"
A=analysis/oskm-clock-polarity
$PY $A/01_clocks.py
$PY $A/02_background.py
