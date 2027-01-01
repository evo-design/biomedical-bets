#!/bin/bash
# Run one or more steps of analysis/cd38-lung-endothelium on a compute node, in order. Submit from the repository
# root, for example:
#   sbatch --wait --job-name=bb_cd38-lung-endothelium_compute analysis/cd38-lung-endothelium/run_step.sbatch 01_gse136831.py
# Python steps run with $BB_PYTHON (default python3); the R export runs with $RSCRIPT (default Rscript, needs Matrix).
# The partition names are specific to our cluster; change or drop them elsewhere.
#SBATCH --job-name=bb_cd38-lung-endothelium
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR/analysis/cd38-lung-endothelium"
D="${BB_DATA:-$SLURM_SUBMIT_DIR/data}/cd38-lung-endothelium"
for s in "$@"; do
    echo "== $s $(date)"
    case "$s" in
        *.R) ${RSCRIPT:-Rscript} "$s" "$D/gse124872/GSE124872_raw_counts_single_cell.RData.gz" "$D/gse124872/export" ;;
        *) ${BB_PYTHON:-python3} -u "$s" ;;
    esac
done
echo "== finished $(date)"
