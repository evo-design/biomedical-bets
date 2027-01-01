#!/bin/bash
#SBATCH --job-name=bb_nell3-placental-loss_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch --wait analysis/nell3-placental-loss/01_compute.sbatch
# Runs step 01 (BLASTP panel, Pfam, miniprot on 22 genomes, tblastn on the syntenic intervals; about 30 to 40 minutes).
# Needs blastp, makeblastdb, tblastn, hmmscan, hmmpress, miniprot, and seqkit on PATH (or MINIPROT for miniprot).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
A=analysis/nell3-placental-loss
${BB_PYTHON:-python3} $A/00_queries.py
cd $A
${BB_PYTHON:-python3} 01_compute.py
