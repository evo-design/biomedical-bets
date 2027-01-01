#!/usr/bin/env bash
# Run the whole wild-mammal-knockouts/nlrp3_molossids analysis from the repository root.
#   bash analysis/wild-mammal-knockouts/nlrp3_molossids/run_all.sh all       # downloads (cached), compute steps, numbers.json, figure 1
#   bash analysis/wild-mammal-knockouts/nlrp3_molossids/run_all.sh figures   # numbers.json and figure 1 from the existing results/
#   bash analysis/wild-mammal-knockouts/nlrp3_molossids/run_all.sh locate    # once: whole-assembly search that gave regions.tsv (SLURM)
#   bash analysis/wild-mammal-knockouts/nlrp3_molossids/run_all.sh list      # once: compare toga_assemblies.tsv with the TOGA server
# Every step of "all" is light (one core, under 2 GB): reading the 681 TOGA tables takes 3 to 15 minutes depending on
# disk speed, and the miniprot alignments to 12 genome regions take under a minute, so nothing is sent to SLURM.
# "all" also checks, without network access, that regions.tsv follows from the committed locus_hits.tsv. The "locate"
# stage regenerates locus_hits.tsv: it downloads six whole assemblies (about 4.1 GB) and aligns the query proteins to
# each with miniprot (three assemblies at a time on 16 threads each: about 30 to 45 seconds per assembly and a peak of
# about 27 GB; the downloads take longer), so it is sent to SLURM.
# Set BB_PYTHON to choose the interpreter (needs pandas, pyarrow, requests, and matplotlib) and MINIPROT to point at a
# miniprot 0.18 binary if it is not on PATH.
set -euo pipefail
stage="${1:-all}"
A=analysis/wild-mammal-knockouts/nlrp3_molossids
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p "${BB_DATA:-data}/logs" $A/results $A/figures
case "$stage" in
  locate)
    sbatch --wait --partition=cpu,cpu_preemptible --job-name=bb_wmk_nlrp3_molossids_locate --cpus-per-task=48 \
      --mem=64G --time=3:00:00 --output="${BB_DATA:-data}/logs/bb_wmk_nlrp3_molossids_locate_%j.log" \
      --wrap "$PY $A/00a_locate_loci.py search"
    exit 0
    ;;
  list)
    $PY $A/00b_list_toga_assemblies.py
    exit 0
    ;;
  all)
    $PY $A/00a_locate_loci.py check
    bash $A/fetch_data.sh
    $PY $A/01_toga.py > /dev/null
    $PY $A/02_miniprot.py > /dev/null
    $PY $A/03_burden.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures|locate|list]" >&2; exit 2 ;;
esac
$PY $A/04_numbers.py > /dev/null
$PY $A/05_fig1.py
