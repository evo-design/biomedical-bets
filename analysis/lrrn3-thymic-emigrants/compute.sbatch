#!/bin/bash
#SBATCH --job-name=bb_lrrn3-thymic-emigrants_compute
# The partitions are specific to our cluster; change or drop them elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=8
#SBATCH --mem=160G
#SBATCH --time=04:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch --wait analysis/lrrn3-thymic-emigrants/compute.sbatch
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
A=analysis/lrrn3-thymic-emigrants
PY="${BB_PYTHON:-python3}"
$PY $A/01_cohorts.py onek1k
$PY $A/01_cohorts.py aida
$PY $A/02_hao.py
$PY $A/03_gse157007.py
echo "compute done"
