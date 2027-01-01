#!/bin/bash
#SBATCH --job-name=bb_fly-atlas-age-runs_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_fly-atlas-age-runs_compute_%j.out
# Decompress the two h5ad files (cached), build pseudobulk counts, and fit the age models. Run from the repository root.
set -euo pipefail
A=analysis/fly-atlas-age-runs
PY="${BB_PYTHON:-python3}"
DATA="${BB_DATA:-data}"
W="$DATA/fly-atlas-age-runs/work"
mkdir -p "$W"
for p in head body; do
  if [ ! -s "$W/afca_$p.h5ad" ]; then
    zcat "$DATA/fly-atlas-age-runs/dl/GSE218661_adata_${p}_S_v1.0.h5ad.gz" > "$W/afca_$p.h5ad.part"
    mv "$W/afca_$p.h5ad.part" "$W/afca_$p.h5ad"
  fi
done
$PY -I $A/02_pseudobulk.py
$PY -I $A/03_models.py
