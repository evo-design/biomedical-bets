#!/usr/bin/env bash
# Step 03: count junction k-mer reads in every run of results/tables/count_jobs.tsv that has no count file yet
# (94 MASTERS runs, 57 GSE224900 runs and 8 MILES runs; about 600 GB of SRA downloads, which are not kept).
# Runs NPAR runs at a time (default 12; the download, dump and grep of one run use about 3 to 5 cores). Count files are kept under
# DATA/metformin-insr-muscle/kmer_counts/, so later runs of the pipeline skip this step.
# Usage from the repository root: bash analysis/metformin-insr-muscle/03_count_kmers.sh [--list]
set -euo pipefail
A=analysis/metformin-insr-muscle
DATA="${BB_DATA:-data}"
todo=$(awk -F'\t' -v d="$DATA/metformin-insr-muscle/kmer_counts" 'NR>1{f=d"/"$2"/"$1".tsv"; if((getline x < f) <= 0) print $1, $2, $3, $4, $5; close(f)}' \
  "$A/results/tables/count_jobs.tsv" | sort -k2,2r -k1,1)   # miles, then masters... order does not matter
n=$(printf '%s' "$todo" | grep -c . || true)
echo "runs still to count: $n"
[ "${1:-}" = "--list" ] && { printf '%s\n' "$todo"; exit 0; }
[ "$n" -eq 0 ] && exit 0
printf '%s\n' "$todo" | xargs -P "${NPAR:-12}" -L 1 bash "$A/count_run.sh"
echo "03_count_kmers.sh: all runs counted"
