#!/usr/bin/env bash
# Count INSR exon 11 (and FAS exon 6) junction k-mer reads in one SRA run, keeping only the counts.
# Usage (from the repository root): bash analysis/metformin-insr-muscle/count_run.sh <run> <cohort> <kmers12|kmers24> <spots> <n_fastq>
# Downloads the run from the SRA open-data bucket on AWS, dumps both mates with fasterq-dump, passes the read sequences
# through a fixed-string grep for the k-mers and deletes the download. Fails if the dump is incomplete: the number of
# reads must be 2 x spots for runs stored as two FASTQ files, and between spots and 2 x spots otherwise.
# Tools: aria2c and fasterq-dump (SRA Toolkit 3.4.1) on PATH, or set ARIA2C and FASTERQ_DUMP.
set -euo pipefail
run=$1; cohort=$2; kset=$3; spots=$4; nfq=$5
A=analysis/metformin-insr-muscle
DATA="${BB_DATA:-data}"
out="$DATA/metformin-insr-muscle/kmer_counts/$cohort/$run.tsv"
[ -s "$out" ] && { echo "have $out"; exit 0; }
mkdir -p "$(dirname "$out")"
tmp="$DATA/metformin-insr-muscle/tmp/$run"; rm -rf "$tmp"; mkdir -p "$tmp"
ktab="$A/results/tables/$kset.tsv"
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="kmer") c=i; next} {print $c}' "$ktab" > "$tmp/kmers.txt"
echo "$(date) start $run ($cohort, $kset)"
"${ARIA2C:-aria2c}" -x 16 -s 16 -k 4M --file-allocation=none --max-tries=10 --retry-wait=10 --quiet=true \
  -d "$tmp" -o "$run.sra" "https://sra-pub-run-odp.s3.amazonaws.com/sra/$run/$run"
[ -e "$tmp/$run.sra.aria2" ] && { echo "ERROR: incomplete download of $run" >&2; exit 1; }
set +o pipefail
"${FASTERQ_DUMP:-fasterq-dump}" --split-spot --stdout -e 4 -t "$tmp" "$tmp/$run.sra" 2> "$tmp/fq.err" \
  | awk -v cf="$tmp/nreads" 'NR%4==2{n++; print} END{print n+0 > cf}' | grep -F -f "$tmp/kmers.txt" > "$tmp/hits.txt"
st=("${PIPESTATUS[@]}"); set -o pipefail
[ "${st[0]}" -eq 0 ] || { echo "ERROR: fasterq-dump failed for $run" >&2; cat "$tmp/fq.err" >&2; exit 1; }
[ "${st[1]}" -eq 0 ] || { echo "ERROR: awk failed for $run" >&2; exit 1; }
[ "${st[2]}" -le 1 ] || { echo "ERROR: grep failed for $run" >&2; exit 1; }
n=$(cat "$tmp/nreads")
if [ "$nfq" -eq 2 ]; then
  [ "$n" -eq $((2 * spots)) ] || { echo "ERROR: $run gave $n reads, expected 2 x $spots" >&2; exit 1; }
else
  [ "$n" -ge "$spots" ] && [ "$n" -le $((2 * spots)) ] || { echo "ERROR: $run gave $n reads for $spots spots" >&2; exit 1; }
fi
"${BB_PYTHON:-python3}" -I "$A/count_hits.py" "$ktab" "$tmp/hits.txt" "$n" "$run" "$out.part"
mv "$out.part" "$out"
rm -rf "$tmp"
echo "$(date) done $run reads=$n"
