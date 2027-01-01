#!/usr/bin/env bash
# Download the public files used by analysis/alt-locus-zeros.
#
# Destinations follow shared/paths.py: DATA = ${BB_DATA:-data}/alt-locus-zeros
#   geo/GSE198520/  rheumatoid synovium before and 12 weeks after TNF blockade (46 patients, 92 biopsies): the
#                   submitters' deposited count matrix, the counts NCBI computed from the same reads, the series matrix
#                   (sample titles and the submitters' processing description) and the series record
#   ref/            NCBI gene_info (Gene ID to symbol, cytogenetic band, Ensembl cross-references); Ensembl release 76
#                   GRCh38 GTF (the annotation of the assembly the submitters report aligning to, which includes the
#                   alternate-locus scaffolds); Ensembl release 85 GTF of patches, haplotypes and scaffolds (a second
#                   definition of alternate-locus genes)
# Run from the repository root. Files that already exist and are non-empty are skipped.
#   bash analysis/alt-locus-zeros/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/alt-locus-zeros/fetch_data.sh   # only check that each URL answers
#
# The analysis used files downloaded on 25 December 2026 (UTC); 01_tables.py records the SHA-256 of every input in
# results/input_sha256.tsv. The GEO record of GSE198520 was last updated on 25 July 2022. NCBI regenerates gene_info
# daily; the copy used is dated 25 December 2026.
set -euo pipefail
DATA="${BB_DATA:-data}/alt-locus-zeros"
CHECK_ONLY="${CHECK_ONLY:-0}"
G=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE198nnn/GSE198520
Q=https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

get "$G/suppl/GSE198520_Raw_gene_count_matrix.txt.gz" "$DATA/geo/GSE198520/GSE198520_Raw_gene_count_matrix.txt.gz"
get "https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE198520&format=file&file=GSE198520_raw_counts_GRCh38.p13_NCBI.tsv.gz" \
    "$DATA/geo/GSE198520/GSE198520_raw_counts_GRCh38.p13_NCBI.tsv.gz"
get "$G/matrix/GSE198520_series_matrix.txt.gz"       "$DATA/geo/GSE198520/GSE198520_series_matrix.txt.gz"
get "$Q?acc=GSE198520&targ=self&form=text&view=brief" "$DATA/geo/GSE198520/GSE198520_series.txt"
get "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz" "$DATA/ref/Homo_sapiens.gene_info.gz"
get "https://ftp.ensembl.org/pub/release-76/gtf/homo_sapiens/Homo_sapiens.GRCh38.76.gtf.gz" "$DATA/ref/Homo_sapiens.GRCh38.76.gtf.gz"
get "https://ftp.ensembl.org/pub/release-85/gtf/homo_sapiens/Homo_sapiens.GRCh38.85.chr_patch_hapl_scaff.gtf.gz" \
    "$DATA/ref/Homo_sapiens.GRCh38.85.chr_patch_hapl_scaff.gtf.gz"
echo "fetch_data.sh done"
