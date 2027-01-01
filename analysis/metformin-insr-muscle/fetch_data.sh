#!/usr/bin/env bash
# Download the small public inputs of the metformin-insr-muscle analysis. Run from the repository root:
#   bash analysis/metformin-insr-muscle/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/metformin-insr-muscle/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/metformin-insr-muscle/. Existing files (or links to cached copies) are kept, so a
# second run downloads nothing. All inputs are open access.
# The raw reads of MASTERS, GSE224900 and eight MILES runs are not kept: 03_count_kmers.sh streams each run from the
# SRA open-data bucket on AWS (https://sra-pub-run-odp.s3.amazonaws.com/sra/<run>/<run>) and keeps only the counts.
set -euo pipefail
DATA="${BB_DATA:-data}"
OWN="$DATA/metformin-insr-muscle"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$OWN"/{recount3,meta,ref}

get() {  # get <url> <destination>
  if [ "$CHECK_ONLY" = "1" ]; then
    code=$(curl -sL --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
    case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; exit 1 ;; esac
    return
  fi
  if [ -s "$2" ]; then echo "have $2"; return; fi
  echo "fetch $1"
  curl -fsSL --retry 5 --retry-delay 10 -o "$2.part" "$1"
  mv "$2.part" "$2"
}

# --- recount3: MILES crossover (SRA project SRP126485), junction counts (MM/RR/ID) and sample metadata ---
R3=https://recount-opendata.s3.amazonaws.com/recount3/release/human/data_sources/sra
for f in ALL.MM ALL.RR ALL.ID; do
  get "$R3/junctions/85/SRP126485/sra.junctions.SRP126485.$f.gz" "$OWN/recount3/sra.junctions.SRP126485.$f.gz"
done
get "$R3/metadata/85/SRP126485/sra.sra.SRP126485.MD.gz" "$OWN/recount3/sra.sra.SRP126485.MD.gz"

# --- run tables (ENA portal) and GEO sample annotation ---
ENA="https://www.ebi.ac.uk/ena/portal/api/filereport?result=read_run&format=tsv"
get "$ENA&accession=SRP280348&fields=run_accession,read_count,base_count,library_layout,fastq_bytes,sample_title" \
    "$OWN/meta/ena_SRP280348.tsv"     # MASTERS (GEO GSE157585)
get "$ENA&accession=PRJNA933087&fields=run_accession,experiment_accession,sample_alias,sample_title,library_layout,read_count,base_count,fastq_bytes" \
    "$OWN/meta/ena_PRJNA933087.tsv"   # GSE224900
get "$ENA&accession=SRP126485&fields=run_accession,read_count,library_layout,fastq_bytes,sample_title" \
    "$OWN/meta/ena_SRP126485.tsv"     # MILES (GEO GSE107894)
get "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE224nnn/GSE224900/soft/GSE224900_family.soft.gz" \
    "$OWN/meta/GSE224900_family.soft.gz"

# --- hg38 sequence around INSR exon 11 and FAS exon 6 (UCSC API, plus strand, 0-based start) for the junction k-mers ---
seq() {  # seq <chrom> <start1> <end1> <destination>
  local url="https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=$1;start=$(($2 - 1));end=$3"
  if [ "$CHECK_ONLY" = "1" ]; then get "$url" /dev/null; return; fi
  if [ -s "$4" ]; then echo "have $4"; return; fi
  echo "fetch $url"
  curl -fsSL --retry 5 "$url" | python3 -I -c "import json,sys; print(json.load(sys.stdin)['dna'].upper())" > "$4.part"
  [ "$(tr -d '\n' < "$4.part" | wc -c)" -eq $(($3 - $2 + 1)) ] || { echo "wrong length for $4" >&2; exit 1; }
  mv "$4.part" "$4"
}
seq chr19 7142990 7152830 "$OWN/ref/insr_chr19_7142990_7152830.txt"
seq chr10 89010500 89012100 "$OWN/ref/fas_chr10_89010500_89012100.txt"
echo "fetch_data.sh: done"
