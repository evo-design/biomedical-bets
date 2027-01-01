#!/bin/bash
#SBATCH --job-name=bb_pgp-oxphos-defects_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/pgp-oxphos-defects/01_compute.sbatch
# Runs steps 01 (HAP1 map), 02 (other screens), 03 (DepMap), 07 (HAP1 map and K562 screens, phosphofructokinase
# isoforms) and 08 (DepMap, phosphofructokinase isoforms) in one job.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
${BB_PYTHON:-python3} analysis/pgp-oxphos-defects/01_hap1.py
${BB_PYTHON:-python3} analysis/pgp-oxphos-defects/02_screens.py
${BB_PYTHON:-python3} analysis/pgp-oxphos-defects/03_depmap.py
${BB_PYTHON:-python3} analysis/pgp-oxphos-defects/07_pfk_hap1.py
${BB_PYTHON:-python3} analysis/pgp-oxphos-defects/08_pfk_depmap.py
