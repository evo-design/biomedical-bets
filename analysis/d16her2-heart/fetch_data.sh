#!/usr/bin/env bash
# Download the public inputs of the d16her2-heart analysis. Run from the repository root:
#   bash analysis/d16her2-heart/fetch_data.sh
# Files land under ${BB_DATA:-data}/public/ (shared) and ${BB_DATA:-data}/d16her2-heart/ (this analysis). Existing files
# are kept, so a second run downloads nothing. Junction counts (Snaptron) and Toil expression values (UCSC Xena) are
# fetched by 01_fetch_junctions.py and 02_fetch_xena.py through their web APIs and cached the same way.
set -euo pipefail
DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
OWN="$DATA/d16her2-heart"
mkdir -p "$PUB/raw" "$PUB/hg38" "$OWN/gtex_portal" "$OWN/snaptron" "$OWN/uniprot" "$OWN/xena"

get() {  # get <url> <destination>
  if [ -s "$2" ]; then echo "have $2"; return; fi
  echo "fetch $1"
  curl -fL --retry 5 --retry-delay 10 -o "$2.part" "$1"
  mv "$2.part" "$2"
}

# GENCODE release 44 (GRCh38) comprehensive annotation: MANE Select exons of ERBB2 and the control genes, and all MANE
# internal exons for the genome-wide skip base rate
get https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz \
    "$PUB/raw/gencode_v44_annotation.gtf.gz"

# UCSC hg38 reference genome (exact-match search for the exon 15-17 junction sequence)
if [ ! -s "$PUB/hg38/hg38.fa" ]; then
  get https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz "$PUB/hg38/hg38.fa.gz"
  gunzip -c "$PUB/hg38/hg38.fa.gz" > "$PUB/hg38/hg38.fa.part" && mv "$PUB/hg38/hg38.fa.part" "$PUB/hg38/hg38.fa"
else
  echo "have $PUB/hg38/hg38.fa"
fi

# UniProt human HER2 (P04626) with isoforms
get "https://rest.uniprot.org/uniprotkb/stream?query=accession:P04626&format=fasta&includeIsoform=true" \
    "$OWN/uniprot/P04626_isoforms.fasta"
get "https://rest.uniprot.org/uniprotkb/P04626.txt" "$OWN/uniprot/P04626.txt"

# Snaptron sample metadata: GTEx v8 (tissue SMTSD, ischaemic time SMTSISCH, RNA integrity SMRIN, Hardy scale DTHHRDY,
# total junction reads junction_coverage) and recount3 TCGA (project, sample type, clinical HER2 fields, barcodes)
get https://snaptron.cs.jhu.edu/data/gtexv2/samples.tsv "$OWN/snaptron/gtexv2_samples.tsv"
get https://snaptron.cs.jhu.edu/data/tcgav2/samples.tsv "$OWN/snaptron/tcgav2_samples.tsv"
# Snaptron srav3h sample metadata for all runs (1.1 GB): sample attributes of the heart studies listed in common.py
get https://snaptron.cs.jhu.edu/data/srav3h/samples.tsv "$OWN/snaptron/srav3h_samples.tsv"

# GTEx portal v8 junction read counts from the consortium's own STAR 2-pass alignment (independent of recount3)
get https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_STARv2.5.3a_junctions.gct.gz \
    "$OWN/gtex_portal/GTEx_Analysis_2017-06-05_v8_STARv2.5.3a_junctions.gct.gz"
get https://storage.googleapis.com/adult-gtex/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt \
    "$OWN/gtex_portal/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"

echo "done"
