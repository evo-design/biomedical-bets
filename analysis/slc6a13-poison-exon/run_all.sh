#!/usr/bin/env bash
# Run the whole slc6a13-poison-exon analysis from the repository root.
#   bash analysis/slc6a13-poison-exon/run_all.sh all       # downloads (cached), steps 01-05, numbers.json, figure
#   bash analysis/slc6a13-poison-exon/run_all.sh figures   # numbers.json and the figure from the existing results/
# Step 01 reads 12 GB of Open Targets parquet and needs about 20 GB of memory, so on a SLURM cluster it is submitted
# with compute.sbatch and this script waits for it (polling once a minute); set BB_NO_SLURM=1 to run it here instead.
# Steps 02-07 each take under a minute on one core. Set BB_PYTHON to an interpreter with pandas, pyarrow, pysam, and
# matplotlib (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/slc6a13-poison-exon
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p $A/results $A/figures data/logs

run_step1() {
  if [ "${BB_NO_SLURM:-0}" = "1" ] || ! command -v sbatch >/dev/null; then
    $PY $A/01_ot_extract.py
    return
  fi
  local job state lost=0
  job=$(sbatch --parsable $A/compute.sbatch)
  job="${job%%;*}"
  echo "submitted step 01 as SLURM job $job (log data/logs/bb_slc6a13-poison-exon_ot_$job.log)"
  while :; do
    sleep 60
    if squeue -h -j "$job" 2>/dev/null | grep -q .; then continue; fi
    state=$(sacct -n -X -P -j "$job" -o State 2>/dev/null | head -1 | awk '{print $1}')
    case "$state" in
      COMPLETED) break ;;
      PENDING|RUNNING|REQUEUED|CONFIGURING|COMPLETING) continue ;;
      "") lost=$((lost + 1)); [ "$lost" -lt 10 ] && continue
          echo "ERROR: SLURM has no record of job $job" >&2; exit 1 ;;
      *) echo "ERROR: step 01 job $job ended as $state" >&2; exit 1 ;;
    esac
  done
  [ -s $A/results/ot_coloc_slc6a13.tsv.gz ] || { echo "ERROR: step 01 wrote no output" >&2; exit 1; }
}

case "$stage" in
  all)
    bash $A/fetch_data.sh
    run_step1
    $PY $A/02_tally.py
    $PY $A/03_exon.py
    $PY $A/04_gwas.py
    $PY $A/05_eqtl_ld.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/06_numbers.py
$PY $A/07_fig1.py
