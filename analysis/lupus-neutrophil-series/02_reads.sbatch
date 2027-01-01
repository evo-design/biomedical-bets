#!/bin/bash
#SBATCH --job-name=bb_lupus-neutrophil-series_reads
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=04:00:00
#SBATCH --output=data/logs/bb_lupus-neutrophil-series_reads_%j.log
# Reads, whole-run comparison and genotyping. Run from the repository root (run_all.sh does this).
# Downloads are cached under DATA/lupus-neutrophil-series/{reads,sra}; a re-run only re-aligns and re-counts.
#   02_build_ref.py      MANE Select CDS reference and minimap2 index
#   03_wholerun.py       SRR28380586 vs SRR28380578, every record (background, about 10 min from the cached SRA files)
#   02_reads_geno.py     per run, 12 runs at a time (about 1-2 h on first download, about 10 min from cache)
#   04_concordance.py    genotype concordance (aggregate only; deletes the per-run allele counts)
#   05_people.py         read identity and independent people
#   06_de.py             differential expression under each labelling (pydeseq2, a few minutes)
set -euo pipefail
A=analysis/lupus-neutrophil-series
PY="${BB_PYTHON_DE:-python3}"
export LNS_MM_THREADS=2
$PY -I $A/02_build_ref.py
$PY -I $A/03_wholerun.py > data/logs/bb_lupus-neutrophil-series_wholerun_${SLURM_JOB_ID}.log 2>&1 &
WR=$!
# genotyped runs first (the long ones), then the read-identity-only runs
awk -F'\t' 'NR>1 && $9==1 {print $2}' $A/results/run_manifest.tsv > data/logs/lns_runs_${SLURM_JOB_ID}.txt
awk -F'\t' 'NR>1 && $9==0 {print $2}' $A/results/run_manifest.tsv >> data/logs/lns_runs_${SLURM_JOB_ID}.txt
FAIL=0
xargs -P 12 -I{} $PY -I $A/02_reads_geno.py {} < data/logs/lns_runs_${SLURM_JOB_ID}.txt || FAIL=1
wait $WR || FAIL=1
rm -f data/logs/lns_runs_${SLURM_JOB_ID}.txt
if [ $FAIL -ne 0 ]; then echo "a step failed" >&2; exit 1; fi
$PY -I $A/04_concordance.py
$PY -I $A/05_people.py
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 $PY -I $A/06_de.py
echo "02_reads.sbatch done"
