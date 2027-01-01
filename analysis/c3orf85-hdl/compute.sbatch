#!/bin/bash
#SBATCH --job-name=bb_c3orf85-hdl_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=01:30:00
#SBATCH --output=data/logs/%x_%j.log
# Steps 1-2: Open Targets locus tables (reads filtered slices of the 26.12 parquet outputs, about 10 GB peak memory)
# and Human Protein Atlas cell-type expression. Submit from the repository root:
#   sbatch --wait analysis/c3orf85-hdl/compute.sbatch
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
PY=${BB_PYTHON:-python3}
A=analysis/c3orf85-hdl
$PY $A/01_ot_locus.py
$PY $A/02_hpa_cells.py
