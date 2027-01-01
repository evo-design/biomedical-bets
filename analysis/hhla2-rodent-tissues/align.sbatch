#!/bin/bash
# Align the two independent guinea-pig RNA-seq cohorts and keep only the reads that reach the five target genes.
# Submitted by fetch_data.sh from the repository root (sbatch --wait); skipped when DATA/align/DONE exists.
#   GSE43013 (Fushan et al. 2015; 3 whole brain, 3 liver, paired-end, read 1 used): every read 1 is streamed from SRA
#     and aligned to the whole guinea-pig genome (RefSeq GCF_034190915.1, minimap2 -ax splice:sr); alignments inside the
#     target gene spans (+-1 kb) are kept.
#   PRJNA580502 (16 guinea-pig libraries: cerebellum, whole brain, liver, kidney, heart, ovary, testis; single-end):
#     every read is streamed and first matched to a five-transcript guinea-pig RefSeq mRNA panel with bowtie2
#     (end-to-end); reads with at most 2 mismatches and MAPQ >= 10 are then placed on the whole genome with minimap2.
# Runs are listed in runs.tsv. The number of reads streamed per run is recorded and checked against ENA's read count.
# Tools on PATH (or set TOOLS_BIN): fastq-dump (SRA toolkit), bowtie2, bowtie2-build, minimap2, samtools; BB_PYTHON
# for the Python helpers. About 1 hour with 32 cores.
#SBATCH --job-name=bb_hhla2-rodent-tissues_align
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=08:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
A=analysis/hhla2-rodent-tissues
D="${BB_DATA:-data}/hhla2-rodent-tissues"
E="${TOOLS_BIN:+$TOOLS_BIN/}"
PY="${BB_PYTHON:-python3}"
OUT=$D/align
T=${TMPDIR:-/tmp}/bb_hhla2_${SLURM_JOB_ID}
rm -rf $OUT/gse43013 $OUT/prjna580502
mkdir -p $OUT/gse43013 $OUT/prjna580502 $T
trap 'rm -rf $T' EXIT
echo "start $(date) on $(hostname)"

# 1. target spans and exons from the RefSeq annotation; genome index; panel index
$PY $A/align_targets.py $D/ref/GCF_034190915.1_mCavPor4.1_genomic.gff.gz $OUT/targets.tsv $OUT/targets_span.bed
${E}minimap2 -x splice:sr -t 16 -d $T/gp.mmi $D/ref/GCF_034190915.1_mCavPor4.1_genomic.fna.gz 2> $OUT/index.log
${E}bowtie2-build -q $D/ref/panel.fa $T/panel
echo "indexes built $(date)"

# 2. GSE43013: read 1 of each paired run, whole-genome alignment (3 runs at a time)
gse() {
  local lab=$1 run=$2
  set -o pipefail
  ${E}fastq-dump --split-spot -Z $run 2> $OUT/gse43013/$lab.fqd.log | awk 'NR%8>=1 && NR%8<=4' \
    | awk -v out=$OUT/gse43013/$lab.nreads '{print} END{print NR/4 > out}' \
    | ${E}minimap2 -ax splice:sr -t 10 $T/gp.mmi - 2> $OUT/gse43013/$lab.mm.log \
    | ${E}samtools view -L $OUT/targets_span.bed - > $OUT/gse43013/$lab.sam
  echo "done GSE43013 $lab $run $(date)"
}
for tissue in brain liver; do
  pids=()
  while IFS=$'\t' read -r cohort lab t run sample; do
    [ "$cohort" = GSE43013 ] && [ "$t" = "$tissue" ] || continue
    gse $lab $run & pids+=($!)
  done < $A/runs.tsv
  for p in "${pids[@]}"; do wait $p; done
done

# 3. PRJNA580502: panel prefilter (8 runs at a time), then one whole-genome placement of all panel reads
prj() {
  local lab=$1 run=$2
  set -o pipefail
  ${E}fastq-dump -Z $run 2> $OUT/prjna580502/$lab.fqd.log \
    | awk -v out=$OUT/prjna580502/$lab.nreads '{print} END{print NR/4 > out}' \
    | ${E}bowtie2 -p 3 --end-to-end --no-unal --no-hd -x $T/panel -U - 2> $OUT/prjna580502/$lab.bt2.log \
    | $PY $A/align_panel_reads.py $lab > $OUT/prjna580502/$lab.panel.fq
  echo "done PRJNA580502 panel $lab $run $(date)"
}
pids=()
while IFS=$'\t' read -r cohort lab t run sample; do
  [ "$cohort" = PRJNA580502 ] || continue
  prj $lab $run & pids+=($!)
  if [ ${#pids[@]} -eq 8 ]; then for p in "${pids[@]}"; do wait $p; done; pids=(); fi
done < $A/runs.tsv
for p in "${pids[@]}"; do wait $p; done
cat $OUT/prjna580502/*.panel.fq | ${E}minimap2 -ax splice:sr -t 16 $T/gp.mmi - 2> $OUT/prjna580502/genome.mm.log \
  | ${E}samtools view -L $OUT/targets_span.bed - > $T/panel_genome.sam
awk -v d=$OUT/prjna580502 -F'\t' '{split($1, a, "__"); print > (d "/" a[1] ".sam")}' $T/panel_genome.sam
rm -f $OUT/prjna580502/*.panel.fq

# 4. every run must have streamed exactly ENA's read count, and every SAM must exist
$PY $A/align_check_totals.py $A/runs.tsv $OUT $D/ena
touch $OUT/DONE
echo "finished $(date)"
