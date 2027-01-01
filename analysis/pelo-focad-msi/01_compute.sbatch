#!/bin/bash
#SBATCH --job-name=bb_pelo-focad-msi_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=01:30:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/pelo-focad-msi/01_compute.sbatch [all|extract]
# "extract" runs only the extraction from the large public matrices; "all" (default) also runs the analyses.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
A=analysis/pelo-focad-msi
PY=${BB_PYTHON:-python3}
$PY $A/01_extract.py
if [ "${1:-all}" = "all" ]; then
  $PY $A/02_depmap.py
  $PY $A/03_sanger.py
fi
