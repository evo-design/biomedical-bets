#!/usr/bin/env bash
# Run the whole wild-mammal-knockouts/alkal1_bats analysis from the repository root.
#   bash analysis/wild-mammal-knockouts/alkal1_bats/run_all.sh all       # downloads (cached), compute job on SLURM, numbers.json, figure
#   bash analysis/wild-mammal-knockouts/alkal1_bats/run_all.sh figures   # numbers.json and figure from the existing results/
# The compute steps (01_toga.py, 02_lesions.py, miniprot on 18 genomes, 03_slot.py, 04_tblastn.py) run as one SLURM job
# (compute.sbatch, 8 cores, 48 GB, about 20 minutes) submitted with sbatch --wait. Set BB_PYTHON to choose the
# interpreter (needs pandas, scipy, and matplotlib), MINIPROT to point at a miniprot 0.18 binary (default: miniprot on PATH),
# and BLAST_BIN at a BLAST+ bin directory (default: tblastn on PATH).
set -euo pipefail
stage="${1:-all}"
A=analysis/wild-mammal-knockouts/alkal1_bats
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p "${BB_DATA:-data}/logs"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    mkdir -p data/logs                  # compute.sbatch writes its log to data/logs under the repository root
    sbatch --wait --export=ALL $A/compute.sbatch
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 05_numbers.py > /dev/null && $PY 06_fig1.py)
