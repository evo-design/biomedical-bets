#!/usr/bin/env bash
# Run the whole metformin-insr-muscle analysis from the repository root.
#   bash analysis/metformin-insr-muscle/run_all.sh all       # downloads (cached), steps 01 to 05, numbers.json, figures
#   bash analysis/metformin-insr-muscle/run_all.sh figures   # numbers.json and both figures from the existing results/
# Step 03 (junction k-mer counts from about 600 GB of SRA reads, 2 to 3 hours) is submitted to SLURM with sbatch --wait
# only if some count files are missing under DATA/metformin-insr-muscle/kmer_counts/; otherwise the kept counts are used.
# Set BB_PYTHON to choose the interpreter (default python3); ARIA2C and FASTERQ_DUMP to point at the SRA tools.
set -euo pipefail
stage="${1:-all}"
A=analysis/metformin-insr-muscle
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_design.py
    $PY $A/02_miles.py
    missing() { bash $A/03_count_kmers.sh --list | awk 'NR == 1 {print $NF}'; }   # awk reads all input (no SIGPIPE)
    if [ "$(missing)" != "0" ]; then
      sbatch --wait --export=ALL --job-name=bb_metformin-insr-muscle_count $A/run_count.sbatch > /dev/null
    fi
    [ "$(missing)" = "0" ] || { echo "run_all.sh: k-mer counts are still missing" >&2; exit 1; }
    $PY $A/04_masters.py
    $PY $A/05_gse224900.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/06_numbers.py > /dev/null
$PY $A/07_fig1.py
$PY $A/08_fig2.py
