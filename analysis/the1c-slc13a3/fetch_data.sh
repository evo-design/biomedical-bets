#!/usr/bin/env bash
# Download the public inputs of the the1c-slc13a3 analysis. Run from the repository root:
#   bash analysis/the1c-slc13a3/fetch_data.sh
# Shared files land under ${BB_PUBLIC:-${BB_DATA:-data}/public}/, analysis files under ${BB_DATA:-data}/the1c-slc13a3/.
# Existing files are kept. Junction counts are fetched (and cached) by 01_fetch_junctions.py from the Snaptron web API
# (https://snaptron.cs.jhu.edu/; compilations tcgav2 = TCGA, gtexv2 = GTEx v8, srav3h = SRA human; recount3
# alignments).
set -euo pipefail
DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
OWN="$DATA/the1c-slc13a3"
mkdir -p "$PUB/raw" "$PUB/hg38" "$OWN/snaptron" "$OWN/shah2023" "$DATA/logs"

get() {  # get <url> <destination> [extra curl args]
  if [ -s "$2" ]; then echo "have $2"; return; fi
  # Reuse an identical copy already downloaded for another analysis in this data folder (hard link, no download).
  local twin
  twin=$(find "$DATA" -maxdepth 3 -path "$DATA/logs" -prune -o -type f -name "$(basename "$2")" -size +0 -print 2>/dev/null \
         | grep -v "^$2$" | head -n 1 || true)
  if [ -n "$twin" ] && ln "$twin" "$2" 2>/dev/null; then echo "linked $twin -> $2"; return; fi
  echo "fetch $1"
  curl -fL --retry 5 --retry-delay 20 "${@:3}" -o "$2.part" "$1"
  mv "$2.part" "$2"
}

# GENCODE release 44 (GRCh38): SLC13A3 MANE Select exons and CDS (predicted protein of the THE1C isoform)
get https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz \
    "$PUB/raw/gencode_v44_annotation.gtf.gz"
# UCSC hg38 RepeatMasker track: the THE1C element that holds the donor splice site
get https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz "$PUB/hg38/rmsk.txt.gz"
# UCSC hg38 genome sequence (THE1C exon and SLC13A3 exons for the open reading frame; 3.1 GB unpacked)
if [ ! -s "$PUB/hg38/hg38.fa" ]; then
  get https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz "$PUB/hg38/hg38.fa.gz"
  gunzip -c "$PUB/hg38/hg38.fa.gz" > "$PUB/hg38/hg38.fa.part" && mv "$PUB/hg38/hg38.fa.part" "$PUB/hg38/hg38.fa"
else
  echo "have $PUB/hg38/hg38.fa"
fi
# UniProt reviewed human proteome (canonical sequences and membrane segments): SLC13A3 check and peptide uniqueness
mkdir -p "$PUB/data/uniprot"
get "https://rest.uniprot.org/uniprotkb/stream?format=tsv&query=%28reviewed%3Atrue%29%20AND%20%28organism_id%3A9606%29&fields=accession%2Cid%2Cgene_primary%2Clength%2Cft_transmem%2Cft_topo_dom%2Csequence" \
    "$PUB/data/uniprot/human_reviewed_proteome.tsv"
# Snaptron sample metadata: TCGA (project, sample type), GTEx v8 (tissue) and SRA human (study, titles, attributes;
# about 1.1 GB)
get https://snaptron.cs.jhu.edu/data/tcgav2/samples.tsv "$OWN/snaptron/tcgav2_samples.tsv"
get https://snaptron.cs.jhu.edu/data/gtexv2/samples.tsv "$OWN/snaptron/gtexv2_samples.tsv"
get https://snaptron.cs.jhu.edu/data/srav3h/samples.tsv "$OWN/snaptron/srav3h_samples.tsv"
# Shah et al. 2023, Nature Genetics 55:631, Supplementary Tables 1-17 (workbook MOESM3; 17,675,476 bytes). The
# publisher's file server sometimes refuses scripted downloads; if so, save the workbook from the article page
# (https://doi.org/10.1038/s41588-023-01349-3, Supplementary Information) to the path below.
get "https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-023-01349-3/MediaObjects/41588_2023_1349_MOESM3_ESM.xlsx" \
    "$OWN/shah2023/41588_2023_1349_MOESM3_ESM.xlsx" -A "Mozilla/5.0"
echo "done"
