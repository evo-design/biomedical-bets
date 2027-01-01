#!/bin/bash
#SBATCH --job-name=bb_c2orf76-myeloma-clones_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --output=data/logs/%x_%j.log
# Heavy steps of the analysis, run from the repository root by run_all.sh (sbatch --wait):
#   1. decompress the GSE232988 h5ad (15.5 GB) into the work folder, extract its plasma cells, delete the copy;
#   2. extract plasma cells from GSE193531 and GSE293872;
#   3. run the within-marrow tests (02_tests.py).
# STEPS=extract or STEPS=tests runs one part only (default: both).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
PY="${BB_PYTHON:-python3}"
A=analysis/c2orf76-myeloma-clones
DL="${BB_DATA:-data}/c2orf76-myeloma-clones"
STEPS="${STEPS:-extract,tests}"
mkdir -p "$DL/work"
if [[ "$STEPS" == *extract* ]]; then
  H5="$DL/work/GSE232988.h5ad"
  echo "$(date) decompressing GSE232988"
  pigz -dc -p "${SLURM_CPUS_PER_TASK:-4}" "$DL/geo/GSE232988_Integrated_processed_data.h5ad.gz" > "$H5.tmp"
  mv "$H5.tmp" "$H5"
  $PY $A/01_extract.py GSE232988 "$H5"
  rm -f "$H5"
  $PY $A/01_extract.py GSE193531
  $PY $A/01_extract.py GSE293872
fi
if [[ "$STEPS" == *tests* ]]; then
  echo "$(date) within-marrow tests"
  $PY $A/02_tests.py
fi
echo "$(date) done"
