#!/usr/bin/env bash
# Download the public files used by analysis/synovium-visit-swap.
#
# Destinations follow shared/paths.py: DATA = ${BB_DATA:-data}/synovium-visit-swap
#   geo/GSE198520/  rheumatoid synovium before and 12 weeks after TNF blockade (46 patients, 92 biopsies):
#                   the submitters' deposited count matrix, the counts NCBI computed from the same reads (the table
#                   GEO2R uses), the series matrix (titles, response, per-visit histology) and the series record
#   ena/            ENA run report for PRJNA815686 (the SRA project of GSE198520: run accessions, read counts)
#   ext/            serial synovial biopsy microarray series used to learn a treatment signature without GSE198520:
#                   GSE24742 (rituximab), GSE45867 (tocilizumab, methotrexate), GSE172188 (abatacept),
#                   GSE57376 (infliximab), with the GPL570 and GPL13158 annotation files
#   r4ra/           R4RA trial synovial RNA-seq (ArrayExpress E-MTAB-11611, ENA PRJEB52174): ENA run report and
#                   the sample attributes (visit, response) of the 90 runs from patients biopsied at weeks 0 and 16
#   ref/            NCBI gene_info (Entrez GeneID to symbol) and Ensembl release 85 GRCh38 cDNA and ncRNA FASTA
#                   (salmon index for the re-quantified runs)
# Reads themselves are streamed from NCBI SRA inside the compute job (02_quant.sh) and deleted after quantification.
# Run from the repository root. Files that already exist and are non-empty are skipped.
#   bash analysis/synovium-visit-swap/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/synovium-visit-swap/fetch_data.sh   # only check that each URL answers
#
# The analysis used files downloaded on 25 December 2026 (UTC); 03_identity.py records the SHA-256 of every input
# in results/input_sha256.tsv. The GEO record of GSE198520 was last updated on 25 July 2022.
set -euo pipefail
A=analysis/synovium-visit-swap
DATA="${BB_DATA:-data}/synovium-visit-swap"
CHECK_ONLY="${CHECK_ONLY:-0}"
PY="${BB_PYTHON:-python3}"
G=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE198nnn/GSE198520
Q=https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi
E=https://ftp.ensembl.org/pub/release-85/fasta/homo_sapiens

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

# GSE198520: deposited counts, NCBI-computed counts, series matrix and record
get "$G/suppl/GSE198520_Raw_gene_count_matrix.txt.gz" "$DATA/geo/GSE198520/GSE198520_Raw_gene_count_matrix.txt.gz"
get "https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE198520&format=file&file=GSE198520_raw_counts_GRCh38.p13_NCBI.tsv.gz" \
    "$DATA/geo/GSE198520/GSE198520_raw_counts_GRCh38.p13_NCBI.tsv.gz"
get "$G/matrix/GSE198520_series_matrix.txt.gz"       "$DATA/geo/GSE198520/GSE198520_series_matrix.txt.gz"
get "$Q?acc=GSE198520&targ=self&form=text&view=brief" "$DATA/geo/GSE198520/GSE198520_series.txt"

# ENA run report of the GSE198520 reads
get "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA815686&result=read_run&fields=run_accession,sample_accession,experiment_accession,sample_alias,sample_title,library_layout,read_count,base_count&format=tsv" \
    "$DATA/ena/PRJNA815686_runs.tsv"
# SRA experiment records of the same 92 runs (original submitted file names), two E-utilities requests of 46
if [ "$CHECK_ONLY" != "1" ]; then
  ids=$(awk -F'\t' 'NR > 1 {print $3}' "$DATA/ena/PRJNA815686_runs.tsv" | sort)
  [ "$(echo "$ids" | wc -l)" -eq 92 ] || { echo "expected 92 SRA experiments" >&2; exit 1; }
  get "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=$(echo "$ids" | head -46 | paste -sd,)" "$DATA/ena/sra_experiments_1.xml"
  sleep 1
  get "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=$(echo "$ids" | tail -46 | paste -sd,)" "$DATA/ena/sra_experiments_2.xml"
fi

# External serial-biopsy microarray series and platform annotations
for gse in GSE24742 GSE45867 GSE172188 GSE57376; do
  get "https://ftp.ncbi.nlm.nih.gov/geo/series/${gse:0:$((${#gse}-3))}nnn/$gse/matrix/${gse}_series_matrix.txt.gz" "$DATA/ext/${gse}_series_matrix.txt.gz"
done
get "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz"         "$DATA/ext/GPL570.annot.gz"
get "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL13nnn/GPL13158/annot/GPL13158.annot.gz"   "$DATA/ext/GPL13158.annot.gz"

# R4RA: ENA run report (submitted file names carry patient and week) and per-sample attributes
get "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJEB52174&result=read_run&fields=run_accession,sample_accession,sample_title,library_layout,read_count,submitted_ftp&format=tsv" \
    "$DATA/r4ra/PRJEB52174_runs.tsv"
if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$DATA/r4ra/r4ra_sample_attrs.tsv" ]; then
  (cd $A && $PY 00_r4ra_attrs.py)   # one ENA sample-XML request per run, about 2 minutes
fi

# References
get "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz" "$DATA/ref/Homo_sapiens.gene_info.gz"
get "$E/cdna/Homo_sapiens.GRCh38.cdna.all.fa.gz" "$DATA/ref/Homo_sapiens.GRCh38.cdna.all.fa.gz"
get "$E/ncrna/Homo_sapiens.GRCh38.ncrna.fa.gz"   "$DATA/ref/Homo_sapiens.GRCh38.ncrna.fa.gz"
echo "fetch_data.sh done"
