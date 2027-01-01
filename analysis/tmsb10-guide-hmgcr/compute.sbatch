#!/bin/bash
#SBATCH --job-name=bb_tmsb10-guide-hmgcr_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=05:00:00
#SBATCH --output=data/logs/%x_%j.log
# The memory- and time-heavy steps, chained in one job (about 45 minutes):
#   05        seed scan of 64,368 K562 and HCT116 spacers around every MANE start site (about 17 minutes, one core)
#   09-10     VIPerturb-seq K562 objects (R, two 3.6-3.8 GB RDS files)
#   07-08     HCT116 pseudobulk from 109 parquet files (46.6 GB) and the HCT116 tests
#   06        genome-wide seed tests in the K562 (ranks over 10,673 x 8,248) and HCT116 screens
#   11        hiPSC per-guide table (1.8 GB gzip, read in chunks)
# Needs results of the light steps 02-04 (run_all.sh runs them first). Submit from the repository root.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
PY="${BB_PYTHON:-python3} -I"
A=analysis/tmsb10-guide-hmgcr
W="${BB_DATA:-data}/tmsb10-guide-hmgcr/work"
mkdir -p "$W"
date
$PY $A/05_seed_scan_all.py
date
for b in A B; do
  ${BB_RSCRIPT:-Rscript} $A/09_bradu_extract.R "${BB_DATA:-data}/tmsb10-guide-hmgcr/dl/bradu/genome_wide_bin$b.RDS" \
      "$W/bradu_bin${b}_cells.tsv.gz"
done
$PY $A/10_bradu.py
date
$PY $A/07_xaira_pseudobulk.py
$PY $A/08_xaira_test.py
date
$PY $A/06_generalise.py k562
$PY $A/06_generalise.py hct116
$PY $A/11_feng.py
date
