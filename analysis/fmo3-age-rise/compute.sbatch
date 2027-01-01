#!/bin/bash
#SBATCH --job-name=bb_fmo3-age-rise_compute
# The partitions are specific to our cluster; change or drop them elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=72G
#SBATCH --time=03:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/fmo3-age-rise/compute.sbatch (run_all.sh does this, or runs this
# file directly with bash when it is already inside a SLURM job). Three streams run side by side: the GTEx models; the
# breast atlas extraction and analysis; and the islet, protein, TGF-beta, IL-13, muscle, and exon 6 steps.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
A=analysis/fmo3-age-rise
PY="${BB_PYTHON:-python3}"
L="data/logs/bb_fmo3-age-rise_${SLURM_JOB_ID:-local}"
mkdir -p data/logs
$PY $A/01_gtex.py > ${L}_gtex.log 2>&1 &
p1=$!
( $PY $A/04_breast_extract.py && $PY $A/05_breast.py ) > ${L}_breast.log 2>&1 &
p2=$!
( for s in 02_islets 03_protein 07_tgfb 08_il13 09_muscle 10_exon6; do echo "== $s"; $PY $A/$s.py; done ) > ${L}_small.log 2>&1 &
p3=$!
status=0
wait $p1 || { echo "GTEx step failed (see ${L}_gtex.log)"; status=1; }
wait $p2 || { echo "breast steps failed (see ${L}_breast.log)"; status=1; }
wait $p3 || { echo "small steps failed (see ${L}_small.log)"; status=1; }
[ $status = 0 ] && echo "compute done"
exit $status
