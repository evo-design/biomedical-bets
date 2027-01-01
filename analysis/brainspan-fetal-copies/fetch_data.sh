#!/usr/bin/env bash
# Download the public files used by analysis/brainspan-fetal-copies.
#
# Destinations follow shared/paths.py: DATA = ${BB_DATA:-data}/brainspan-fetal-copies
#   releases/   the five BrainSpan developmental transcriptome matrices (brainspan.org, "Download" page):
#                 267666525  RNA-Seq Gencode v10 summarized to genes   (genes_matrix_csv.zip; the current release)
#                 267666524  RNA-Seq Gencode v10 summarized to exons   (exons_matrix_csv.zip)
#                 267666529  RNA-Seq Gencode v3c summarized to genes   (superseded_genes_matrix_csv.zip)
#                 267666528  RNA-Seq Gencode v3c summarized to exons   (superseded_exons_matrix_csv.zip)
#                 267666527  Exon microarray summarized to genes        (gene_array_matrix_csv.zip)
#   allen/      directory listings of the Allen Institute download server for the per-sample coverage files
#               (bigWig) and read alignments (MRF), 22 bigWig files, 7 MRF zip archives, and the member list of
#               every MRF zip archive in both alignment directories (read from each archive's central directory with
#               HTTP range requests by 00_zip_directories.py, without downloading the archives)
#   genesets/   autism (ASC, Satterstrom et al. 2020) and schizophrenia (SCHEMA, Singh et al. 2022) exome gene
#               results, SFARI Gene list, HGNC complete set (protein-coding background)
#   abadata/    Bioconductor ABAData 1.24.0 (the BrainSpan values bundled with the ABAEnrichment package)
#   pylib/      pyBigWig and pyreadr wheels installed with pip --target (only when the interpreter lacks them)
# Run from the repository root. Files that already exist and are non-empty are skipped.
#   bash analysis/brainspan-fetal-copies/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/brainspan-fetal-copies/fetch_data.sh   # only check that each URL answers
#
# The analysis used files downloaded on December 27, 2026; 01_matrices.py records the SHA-256 of every release zip
# in results/input_sha256.tsv. The brainspan.org server reports Last-Modified October 8, 2013 for the v10 matrices
# and July 24, 2013 for the v3c matrices.
set -euo pipefail
A=analysis/brainspan-fetal-copies
DATA="${BB_DATA:-data}/brainspan-fetal-copies"
CHECK_ONLY="${CHECK_ONLY:-0}"
PY="${BB_PYTHON:-python3}"
BS=https://www.brainspan.org/api/v2/well_known_file_download
AL=https://download.alleninstitute.org/brainspan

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
  curl -fsSL --retry 4 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# BrainSpan release matrices
get "$BS/267666525" "$DATA/releases/v10_genes.zip"
get "$BS/267666524" "$DATA/releases/v10_exons.zip"
get "$BS/267666529" "$DATA/releases/v3c_genes.zip"
get "$BS/267666528" "$DATA/releases/v3c_exons.zip"
get "$BS/267666527" "$DATA/releases/array_genes.zip"

# Allen download server: listings, coverage files (bigWig) and read alignments (MRF)
get "$AL/MRF_BigWig_Gencode_v10/bigwig/" "$DATA/allen/listing_v10_bigwig.html"
get "$AL/MRF_BigWig_Gencode_v10/mrf/"    "$DATA/allen/listing_v10_mrf.html"
get "$AL/MRF/"                           "$DATA/allen/listing_v3c_mrf.html"
# late-fetal specimens HSB169 (25 pcw) and HSB168 (26 pcw), their matrix partners HSB172 (3 yrs) and HSB113 (12 pcw),
# the 13 pcw specimen HSB103, and genuine late-fetal specimens HSB194 (37 pcw) and HSB159 (24 pcw) as controls
for f in HSB169.A1C HSB168.CBC HSB168.DFC HSB168.STC HSB168.V1C HSB172.ITC HSB172.V1C HSB172.AMY HSB172.A1C \
         HSB172.STC HSB172.CBC HSB113.HIP HSB113.AMY HSB103.STR HSB103.HIP HSB194.A1C HSB194.V1C HSB194.DFC \
         HSB194.STC HSB194.CBC HSB159.A1C HSB159.V1C; do
  get "$AL/MRF_BigWig_Gencode_v10/bigwig/$f.bw" "$DATA/allen/bigwig/$f.bw"
done
for h in HSB169 HSB168 HSB172 HSB107; do
  get "$AL/MRF_BigWig_Gencode_v10/mrf/$h.zip" "$DATA/allen/mrf_v10/$h.zip"
done
for h in H376_V_51 H376_V_52 H376_IV_51; do
  get "$AL/MRF/$h.zip" "$DATA/allen/mrf_v3c/$h.zip"
done
if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$DATA/allen/zip_members.tsv" ]; then
  (cd $A && $PY 00_zip_directories.py)   # one HEAD and one 256 kB range request per archive, about 2 minutes
fi

# Gene sets and background
get "https://atgu-exome-browser-data.s3.amazonaws.com/ASC/ASC_gene_results.tsv.bgz"       "$DATA/genesets/ASC_gene_results.tsv.bgz"
get "https://atgu-exome-browser-data.s3.amazonaws.com/SCHEMA/SCHEMA_gene_results.tsv.bgz" "$DATA/genesets/SCHEMA_gene_results.tsv.bgz"
get "https://gene.sfari.org/wp-content/themes/sfari-gene/utilities/download-csv.php?api-endpoint=genes" "$DATA/genesets/sfari_genes.csv"
get "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt" "$DATA/genesets/hgnc_complete_set.txt"

# ABAData 1.24.0 (Bioconductor 3.14)
get "https://bioconductor.org/packages/3.14/data/experiment/src/contrib/ABAData_1.24.0.tar.gz" "$DATA/abadata/ABAData_1.24.0.tar.gz"
if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$DATA/abadata/ABAData/data/dataset_5_stages.rda" ]; then
  tar -xzf "$DATA/abadata/ABAData_1.24.0.tar.gz" -C "$DATA/abadata" ABAData/data
fi

# Readers for bigWig and .rda files, if the interpreter lacks them
if [ "$CHECK_ONLY" != "1" ]; then
  if ! PYTHONPATH="$DATA/pylib" $PY -c "import pyBigWig, pyreadr" 2>/dev/null; then
    $PY -m pip install --quiet --no-deps --target "$DATA/pylib" pybigwig==0.3.30 pyreadr==0.5.9
  fi
fi
echo "fetch_data.sh done"
