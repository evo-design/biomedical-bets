#!/bin/bash
#SBATCH --job-name=bb_anti-il1a-olink_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/bb_anti-il1a-olink_compute_%j.log
# Steps 1 and 2 of analysis/anti-il1a-olink (about 6 minutes, under 3 GB). Submitted from the repository root by run_all.sh.
set -euo pipefail
PY="${BB_PYTHON:-python3}"
"$PY" -I analysis/anti-il1a-olink/01_ld.py
"$PY" -I analysis/anti-il1a-olink/02_assoc.py
