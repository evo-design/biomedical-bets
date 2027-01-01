#!/bin/bash
#SBATCH --job-name=bb_dll3-opcs_outside
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=12
#SBATCH --mem=48G
#SBATCH --time=03:00:00
#SBATCH --output=data/logs/%x_%j.log
# Two outside cohorts from GEO: Garcia 2022 (R extracts the counts, Python types nuclei) and Yang 2022.
# Submit from the repository root: sbatch analysis/dll3-opcs/03_outside.sbatch
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 NUMBA_NUM_THREADS=4
DL="${BB_DATA:-data}/dll3-opcs"
mkdir -p "$DL/garcia"
T=$(mktemp -d "$DL/tmp_garcia.XXXX")
zcat "$DL/garcia_geo/GSE173731_brain.BBB.human.counts.rds.gz" > "$T/counts.rds"
zcat "$DL/garcia_geo/GSE173731_brain.BBB.human.meta.rds.gz" > "$T/meta.rds"
${BB_RSCRIPT:-Rscript} analysis/dll3-opcs/03_garcia_extract.R "$T/counts.rds" "$T/meta.rds" \
    "$DL/garcia/cells.tsv.gz" "$DL/garcia/meta.tsv.gz"
rm -rf "$T"
${BB_PYTHON:-python3} analysis/dll3-opcs/03_garcia.py
${BB_PYTHON:-python3} analysis/dll3-opcs/04_yang.py
