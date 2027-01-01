#!/bin/bash
#SBATCH --job-name=bb_guinea-pig-dcr3_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=32
#SBATCH --mem=120G
#SBATCH --time=04:00:00
#SBATCH --output=data/logs/bb_guinea-pig-dcr3_compute_%j.log
# Compute steps of analysis/guinea-pig-dcr3, chained in one job (about 10 minutes). Submitted from the repository root
# by run_all.sh. MINIPROT, DIAMOND, MINIMAP2, and SAMTOOLS choose the binaries (versions used: miniprot 0.18-r281,
# DIAMOND 2.2.9, minimap2 2.31-r1302, samtools 1.25).
set -euo pipefail
PY="${BB_PYTHON:-python3}"
MP="${MINIPROT:-miniprot}"; DM="${DIAMOND:-diamond}"; MM2="${MINIMAP2:-minimap2}"; ST="${SAMTOOLS:-samtools}"
A=analysis/guinea-pig-dcr3
D="${BB_DATA:-data}/guinea-pig-dcr3"
W=$D/work
mkdir -p $W
$MP --version; $DM version; $MM2 --version; $ST --version | head -1
(cd $A && $PY 01_queries.py)

# 1. miniprot: every query against each assembly, up to ten alignments per query down to 30% of the best score,
#    four assemblies at a time with eight threads each
stems=$(cd $A && $PY -c "from common import ASSEMBLIES; print(' '.join(a[0]+':'+a[4] for a in ASSEMBLIES))")
run_mp() {
  local n=${1%%:*} g=${1#*:}
  "$MP" -t 8 --gff --trans --outs=0.3 --outn=10 -p 0.3 -N 30 "$D/genomes/${g}_genomic.fna.gz" "$W/query.faa" \
    > "$W/mp_$n.gff.tmp" 2> "$W/mp_$n.log"
  mv "$W/mp_$n.gff.tmp" "$W/mp_$n.gff"
  echo "$n alignments $(grep -c '^##PAF' "$W/mp_$n.gff")"
}
export -f run_mp; export MP D W
printf '%s\n' $stems | xargs -P 4 -I{} bash -c 'run_mp {}'
for s in $stems; do [ -s "$W/mp_${s%%:*}.gff" ] || { echo "ERROR: no miniprot output for ${s%%:*}" >&2; exit 1; }; done
(cd $A && $PY 02_models.py)

# 2. reverse search of every model against the human proteome
"$DM" makedb --in $W/mane.faa -d $W/mane --quiet
"$DM" blastp -q $W/models.faa -d $W/mane -o $W/models_vs_mane.tsv.tmp --more-sensitive -k 5 -e 1e-5 -p 32 --quiet \
  --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore
sort -k1,1 -k8,8gr -k2,2 $W/models_vs_mane.tsv.tmp > $W/models_vs_mane.tsv; rm $W/models_vs_mane.tsv.tmp
(cd $A && $PY 03_calls.py)

# 3. guinea pig colon RNA-seq (read 1 of two runs) spliced to mCavPor4.1; reads (MAPQ >= 20, primary) over each region
G=$D/genomes/GCF_034190915.1_mCavPor4.1_genomic.fna.gz
"$MM2" -ax splice:sr -t 32 --secondary=no $G $D/sra/SRR18919721_1.fastq $D/sra/SRR18919723_1.fastq 2> $W/mm2.log \
  | "$ST" sort -@ 8 -m 2G -o $W/colon.bam.tmp -
mv $W/colon.bam.tmp $W/colon.bam
"$ST" index $W/colon.bam
"$ST" flagstat $W/colon.bam > $W/colon.flagstat
"$ST" view -c -F 0x904 -q 20 $W/colon.bam > $W/colon.q20_total
tail -n +2 $A/results/rna_regions.tsv | while IFS=$'\t' read -r g c s e strand; do
  "$ST" view -F 0x904 -q 20 $W/colon.bam "$c:$((s + 1))-$e" | cut -f 2-6 > $W/rna_$g.txt
done
(cd $A && $PY 04_toga.py && $PY 05_refseq.py && $PY 06_rna.py)
