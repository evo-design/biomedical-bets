#!/bin/bash
#SBATCH --job-name=bb_timm21-atp-synthase_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/timm21-atp-synthase/01_compute.sbatch [all|extract]
# "extract" runs only the extraction from the public files; "all" (default) also runs the analysis.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
A=analysis/timm21-atp-synthase
PY=${BB_PYTHON:-python3}
$PY $A/01_extract.py
if [ "${1:-all}" = "all" ]; then
  $PY $A/02_analysis.py
fi
