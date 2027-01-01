#!/bin/bash
#SBATCH --job-name=bb_gmip-guide-mrps33_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --output=data/logs/%x_%j.log
# The memory- and time-heavy steps, chained in one job (about 20 to 25 minutes):
#   02  rows for eight measured genes from the X-Atlas/Orion HCT116 and HEK293T differential-expression tables (5.2 GB)
#   06  seed scan of the 21,418 K562 genome-wide guides around every MANE start site, and the scope tests
#   03  summed UMIs per guide pair for eight genes from the 109 X-Atlas/Orion HCT116 single-cell files (46.6 GB)
# Submit from the repository root (run_all.sh does this with sbatch --wait).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
PY="${BB_PYTHON:-python3} -I"
A=analysis/gmip-guide-mrps33
date
$PY $A/02_orion.py
date
$PY $A/06_scope_scan.py
date
$PY $A/03_xaira_pairs.py
date
