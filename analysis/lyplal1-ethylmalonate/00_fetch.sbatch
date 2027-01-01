#!/bin/bash
#SBATCH --job-name=bb_lyplal1-ethylmalonate_fetch
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/lyplal1-ethylmalonate/00_fetch.sbatch
# Runs fetch_data.sh on a cluster node (first download: about 10 minutes and about 200 MB, mostly the first 40 MB of
# each of the two unindexed protein QTL files and the 74 MB GWAS Catalog zip).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
bash analysis/lyplal1-ethylmalonate/fetch_data.sh
