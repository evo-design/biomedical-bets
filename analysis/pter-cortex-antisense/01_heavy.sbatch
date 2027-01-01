#!/bin/bash
#SBATCH --job-name=bb_pter-cortex-antisense_heavy
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_pter-cortex-antisense_heavy.%j.log
# Downloads (cached) and the two memory-heavy steps of analysis/pter-cortex-antisense, run from the repository root:
# recount3 GTEx brain gene TPM and junction counts (05), and SEA-AD single-nucleus counts (07).
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
A=analysis/pter-cortex-antisense
PY="${BB_PYTHON:-python3}"
bash $A/fetch_data.sh
$PY $A/05_recount3.py
$PY $A/07_seaad.py
