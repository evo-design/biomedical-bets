#!/usr/bin/env bash
# Align the first 30 million read pairs of four public SRA runs to primary hg38 with minimap2 (short-read mode).
# Read 1 carries the 10x cell barcode (16 nt) and UMI (12 nt); both are written into the read name of read 2
# (<spot>_<CB>_<UMI>), which is aligned. Primary alignments with MAPQ >= 30 are kept.
# Outputs (cached; delete a file to redo it): DATA/readthrough-undercount/work/ref/hg38.primary.sr.mmi,
#   DATA/readthrough-undercount/aln/<run>.bam (+ .bai)
# Tools: fastq-dump (SRA Toolkit 3.4.1), minimap2 2.31, samtools 1.13. Set SRA_BIN to the folder holding fastq-dump
# and minimap2 if they are not on PATH.
set -euo pipefail
DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
REF="$DATA/readthrough-undercount/work/ref"
ALN="$DATA/readthrough-undercount/aln"
N=30000000
THREADS="${SLURM_CPUS_PER_TASK:-8}"
[ -n "${SRA_BIN:-}" ] && export PATH="$SRA_BIN:$PATH"
mkdir -p "$REF" "$ALN"

if [ ! -s "$REF/hg38.primary.sr.mmi" ]; then
  samtools faidx "$PUB/hg38/hg38.fa" $(for c in $(seq 1 22) X Y M; do echo chr$c; done) > "$REF/hg38.primary.fa"
  samtools faidx "$REF/hg38.primary.fa"
  minimap2 -x sr -t "$THREADS" -d "$REF/hg38.primary.sr.mmi.part" "$REF/hg38.primary.fa"
  mv "$REF/hg38.primary.sr.mmi.part" "$REF/hg38.primary.sr.mmi"
fi

align() {  # align RUN THREADS
  local run=$1 t=$2
  if [ -s "$ALN/$run.bam.bai" ]; then echo "have $ALN/$run.bam"; return 0; fi
  fastq-dump -X $N --split-files -Z "$run" 2> "$ALN/$run.fastqdump.log" \
   | awk 'NR%8==2{cb=substr($0,1,16);umi=substr($0,17,12)} NR%8==5{n=$1} NR%8==6{s=$0} NR%8==0{print n"_"cb"_"umi; print s; print "+"; print $0}' \
   | minimap2 -ax sr -t "$t" --secondary=no "$REF/hg38.primary.sr.mmi" - 2> "$ALN/$run.minimap2.log" \
   | samtools view -u -q 30 -F 0x904 - | samtools sort -@ 2 -m 1G -T "$ALN/$run.tmp" -o "$ALN/$run.part.bam" -
  grep -q "Written $N spots" "$ALN/$run.fastqdump.log" || { echo "fastq-dump did not write $N spots for $run" >&2; return 1; }
  mv "$ALN/$run.part.bam" "$ALN/$run.bam"
  samtools index "$ALN/$run.bam"
  echo "aligned $run: $(samtools idxstats "$ALN/$run.bam" | awk '{s+=$3} END{print s}') primary MAPQ>=30 alignments"
}

# SRR13005783 = GSE161045 CTRL1 (GSM4888887); SRR13005791 = GSE161045 PD1 (GSM4888895);
# SRR32883897 = GSE293075 human putamen replicate 1 (GSM8875870); SRR32883911 = GSE293075 human caudate replicate 1 (GSM8875864)
# Two runs at a time (each minimap2 process holds the 8.6 GB index in memory).
T=$(( THREADS / 2 > 2 ? THREADS / 2 : 2 ))
for pair in "SRR13005783 SRR13005791" "SRR32883897 SRR32883911"; do
  pids=()
  for run in $pair; do
    align "$run" "$T" &
    pids+=($!)
  done
  for p in "${pids[@]}"; do wait "$p"; done
done
echo "alignments done"
