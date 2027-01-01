#!/bin/bash
#SBATCH --job-name=bb_ras-creatine-selection_extract
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_ras-creatine-selection_extract_%j.log
# Extract TCGA (EB++ RNA, MC3, ABSOLUTE, CDR) and DepMap/CCLE columns into DATA/ras-creatine-selection/intermediate/.
# Submit from the repository root: sbatch --wait analysis/ras-creatine-selection/01_extract.sbatch
set -euo pipefail
PY="${BB_PYTHON:-python3}"
$PY analysis/ras-creatine-selection/01_extract_tcga.py
$PY analysis/ras-creatine-selection/02_extract_depmap.py
