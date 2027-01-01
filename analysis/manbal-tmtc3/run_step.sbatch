#!/bin/bash
#SBATCH --job-name=bb_manbal-tmtc3_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/bb_manbal-tmtc3_compute_%j.log
# Compute steps of analysis/manbal-tmtc3 (submitted from the repository root by run_all.sh; about 5 minutes).
set -euo pipefail
PY="${BB_PYTHON:-python3}"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
$PY -I analysis/manbal-tmtc3/01_pulldown.py
$PY -I analysis/manbal-tmtc3/02_coabundance.py
$PY -I analysis/manbal-tmtc3/03_context.py
