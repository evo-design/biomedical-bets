#!/bin/bash
# Read the first 4,000,000 spots of each liver RNA run in rnaseq_runs.tsv from NCBI SRA (fastq-dump) and keep them as
# gzipped FASTQ under ${BB_DATA:-data}/wild-mammal-knockouts/apoc3_camelids/rnaseq/. Called by fetch_data.sh when the files are
# missing; submit from the repository root. About 10 to 20 minutes per run, most of it network transfer.
#SBATCH --job-name=bb_wmk_apoc3_camelids_rnafetch
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=03:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
A=analysis/wild-mammal-knockouts/apoc3_camelids
OWN="${BB_DATA:-data}/wild-mammal-knockouts/apoc3_camelids"
SRA_BIN="${SRA_BIN:-}"
FASTQ_DUMP="${SRA_BIN:+$SRA_BIN/}fastq-dump"
mkdir -p "$OWN/rnaseq"
while IFS=$'\t' read -r run bioproject species tissue spots; do
  case "$run" in run|"#"*|"") continue ;; esac
  dest="$OWN/rnaseq/${run}_first${spots}.fastq.gz"
  if [ -s "$dest" ]; then echo "have $dest"; continue; fi
  echo "fastq-dump $run (first $spots spots) $(date +%T)"
  "$FASTQ_DUMP" -X "$spots" --split-spot --stdout "$run" 2> "$OWN/rnaseq/$run.fastq-dump.log" | gzip -c > "$dest.part"
  grep -q "Written $spots spots" "$OWN/rnaseq/$run.fastq-dump.log" || { echo "fastq-dump $run did not write $spots spots" >&2; exit 1; }
  mv "$dest.part" "$dest"
  echo "done $run $(date +%T)"
done < "$A/rnaseq_runs.tsv"
