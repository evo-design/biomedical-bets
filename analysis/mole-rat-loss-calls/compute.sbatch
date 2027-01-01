#!/bin/bash
#SBATCH --job-name=bb_mole-rat-loss-calls_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/bb_mole-rat-loss-calls_compute_%j.log
# Compute steps of analysis/mole-rat-loss-calls, chained in one job (about 10 minutes; miniprot peaks near 20 GB).
# Submitted from the repository root by run_all.sh. MINIPROT chooses the miniprot binary (version 0.18-r281 was used).
set -euo pipefail
PY="${BB_PYTHON:-python3}"
MP="${MINIPROT:-miniprot}"
A=analysis/mole-rat-loss-calls
D="${BB_DATA:-data}/mole-rat-loss-calls"
W=$D/work
$MP --version
(cd $A && $PY 01_queries.py)
# 1. every query against each assembly, up to five alignments per query
for pair in hetgla1:GCA_000230445.1_HetGla_1.0 hetgla2:GCF_000247695.1_HetGla_female_1.0 \
            lr2025:GCF_053883595.1_H.glaber_assembly_v1.0 lr2026:GCA_988278965.1_mHetGla1.1.hap1; do
  n=${pair%%:*}; g=${pair#*:}
  $MP -t 8 --gff --outn=5 -I "$D/genomes/${g}_genomic.fna.gz" $W/query.faa > $W/$n.gff.tmp
  mv $W/$n.gff.tmp $W/$n.gff
  c=$(grep -c '^##PAF' $W/$n.gff || true)
  [ "$c" -gt 0 ] || { echo "ERROR: no alignments for $n" >&2; exit 1; }
  echo "$n alignments $c"
done
# 2. secondary copies of the eight genes (down to 20% of the best score) in the 2011 and 2025 assemblies
for pair in hetgla1:GCA_000230445.1_HetGla_1.0 lr2025:GCF_053883595.1_H.glaber_assembly_v1.0; do
  n=${pair%%:*}; g=${pair#*:}
  $MP -t 8 --gff --outn=10 --outs=0.2 -I "$D/genomes/${g}_genomic.fna.gz" $W/query8.faa > $W/sec_$n.gff.tmp
  mv $W/sec_$n.gff.tmp $W/sec_$n.gff
  echo "sec_$n alignments $(grep -c '^##PAF' $W/sec_$n.gff)"
done
(cd $A && $PY 02_parse.py && $PY 03_annotation.py)
