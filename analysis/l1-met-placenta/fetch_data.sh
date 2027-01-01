#!/usr/bin/env bash
# Download the public inputs of the l1-met-placenta analysis. Run from the repository root:
#   bash analysis/l1-met-placenta/fetch_data.sh
# Shared files land under ${BB_PUBLIC:-${BB_DATA:-data}/public}/, analysis files under ${BB_DATA:-data}/l1-met-placenta/.
# Existing files are kept. Junction counts are fetched (and cached) by 03_fetch_junctions.py and 08_null_scan.py from
# the Snaptron web API (https://snaptron.cs.jhu.edu/; compilations tcgav2 = TCGA, gtexv2 = GTEx v8, srav3h = SRA
# human; recount3 alignments). Species alignments and the orthologous target-exon sequences are fetched (and
# cached) by 10_species.py from the UCSC API.
set -euo pipefail
DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
OWN="$DATA/l1-met-placenta"
mkdir -p "$PUB/raw" "$PUB/hg38" "$OWN/snaptron" "$DATA/logs"

get() {  # get <url> <destination>
  if [ -s "$2" ]; then echo "have $2"; return; fi
  echo "fetch $1"
  curl -fL --retry 5 --retry-delay 20 -o "$2.part" "$1"
  mv "$2.part" "$2"
}

# GENCODE release 44 (GRCh38): exon coordinates of MET, the positive-control genes and annotated junctions
get https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz \
    "$PUB/raw/gencode_v44_annotation.gtf.gz"
# UCSC hg38 RepeatMasker track: the L1PA2 in MET intron 2 and the TE class of every junction end in the null set
get https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz "$PUB/hg38/rmsk.txt.gz"
# UCSC hg38 genome sequence (splice motif and k-mer uniqueness of the junction flanks; 3.1 GB unpacked)
if [ ! -s "$PUB/hg38/hg38.fa" ]; then
  get https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz "$PUB/hg38/hg38.fa.gz"
  gunzip -c "$PUB/hg38/hg38.fa.gz" > "$PUB/hg38/hg38.fa.part" && mv "$PUB/hg38/hg38.fa.part" "$PUB/hg38/hg38.fa"
else
  echo "have $PUB/hg38/hg38.fa"
fi
# Its .fai index (08_null_scan.py reads the chromosome lengths), built once with pyfaidx; the result matches samtools
# faidx
if [ ! -s "$PUB/hg38/hg38.fa.fai" ]; then
  echo "index $PUB/hg38/hg38.fa"
  ${BB_PYTHON:-python3} -c "import pyfaidx, sys; pyfaidx.Faidx(sys.argv[1])" "$PUB/hg38/hg38.fa"
fi
# Snaptron sample metadata: TCGA (project, sample type), GTEx v8 (tissue, ischaemic time) and SRA human (study,
# titles, attributes, library selection, depth; about 1.1 GB)
get https://snaptron.cs.jhu.edu/data/tcgav2/samples.tsv "$OWN/snaptron/tcgav2_samples.tsv"
get https://snaptron.cs.jhu.edu/data/gtexv2/samples.tsv "$OWN/snaptron/gtexv2_samples.tsv"
get https://snaptron.cs.jhu.edu/data/srav3h/samples.tsv "$OWN/snaptron/srav3h_samples.tsv"
echo "done"
