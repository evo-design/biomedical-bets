#!/bin/bash
# Fetch one run for reads_fetch.sbatch. Usage: reads_one.sh liver|logan RUN [SPOTS]
#   liver RUN SPOTS  download the RNA run from NCBI SRA (prefetch, fasterq-dump), keep the sequence of every read that
#                    contains a 25-mer of the CDS of the four liver genes (liver/cds_kmers25.txt) in liver/RUN.reads.txt,
#                    and the number of reads read in liver/RUN.nreads (must equal twice the number of spots).
#   logan RUN        stream the run's Logan contigs (assembled per run from the raw reads; Chikhi et al. 2024) and keep
#                    the contigs that span the ABCG8 codon 163 site (logan_scan.py) in logan/RUN.flank.tsv.
set -euo pipefail
mode=$1; run=$2
A=analysis/wild-mammal-knockouts/abcg8_seals
OWN="${BB_DATA:-data}/wild-mammal-knockouts/abcg8_seals"
SRA_BIN="${SRA_BIN:-}"
PY="${BB_PYTHON:-python3}"
ZSTD="${ZSTD:-zstd}"
case "$mode" in
  liver)
    spots=$3
    dest="$OWN/liver/$run.reads.txt"
    if [ -s "$dest" ] && [ -s "$OWN/liver/$run.nreads" ]; then echo "have $run"; exit 0; fi
    tmp="$OWN/tmp/$run"; rm -rf "$tmp"; mkdir -p "$tmp"
    echo "prefetch $run $(date +%T)"
    "${SRA_BIN:+$SRA_BIN/}prefetch" --max-size 60g -O "$tmp" "$run" > "$tmp/prefetch.log" 2>&1
    echo "fasterq-dump $run $(date +%T)"
    "${SRA_BIN:+$SRA_BIN/}fasterq-dump" --split-spot --stdout -e 2 -t "$tmp/fq" "$tmp/$run/$run".sra* 2> "$tmp/fqd.log" \
      | awk -v n="$tmp/nreads" 'NR % 4 == 2 {print; c++} END {print c > n}' \
      | { grep -F -f "$OWN/liver/cds_kmers25.txt" || [ $? -eq 1 ]; } > "$dest.part"
    nreads=$(cat "$tmp/nreads")
    if [ "$nreads" != "$((2 * spots))" ]; then echo "$run: read $nreads reads, expected $((2 * spots))" >&2; exit 1; fi
    echo "$nreads" > "$OWN/liver/$run.nreads"
    mv "$dest.part" "$dest"
    rm -rf "$tmp"
    echo "done $run $(wc -l < "$dest") candidate reads of $nreads $(date +%T)"
    ;;
  logan)
    dest="$OWN/logan/$run.flank.tsv"
    if [ -s "$dest" ] && grep -q '^# contigs scanned' "$dest"; then echo "have $run"; exit 0; fi
    mkdir -p "$OWN/logan"
    echo "logan $run $(date +%T)"
    curl -fsSL --retry 10 --retry-delay 20 "https://s3.amazonaws.com/logan-pub/c/$run/$run.contigs.fa.zst" \
      | "$ZSTD" -dc | "$PY" -I "$A/logan_scan.py" "$run" > "$dest.part"
    mv "$dest.part" "$dest"
    echo "done logan $run $(date +%T)"
    ;;
  *) echo "usage: $0 liver|logan RUN [SPOTS]" >&2; exit 2 ;;
esac
