#!/usr/bin/env bash
# Download every public input of analysis/replaceable-lineages. Run from the repository root:
#   bash analysis/replaceable-lineages/fetch_data.sh                 # download what is missing (about 2 GB)
#   CHECK_ONLY=1 bash analysis/replaceable-lineages/fetch_data.sh    # only check that every URL answers
# Destinations follow shared/paths.py: PUB = ${BB_PUBLIC:-$BB_DATA/public} (shared copies of HPA and HGNC) and
# DL = ${BB_DATA:-data}/replaceable-lineages/dl (this analysis). Existing non-empty files are kept, so a cached copy may
# be linked in place and a second run downloads nothing. MD5 sums of the files used are in md5sums.txt and are checked
# before use by 01_acs.py (ACS XML), 02_surface.py (HPA, SURFY, HGNC), and 03_tcga_extract.py (TCGA). All inputs are
# open access.
set -euo pipefail
DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/replaceable-lineages/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fL --retry 5 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ------------------------------------------------ American Cancer Society, Cancer statistics 2026 and 2025 (open full
# text, JATS XML from Europe PMC); Table 1 gives estimated new cases and deaths by site for the United States
EPMC=https://www.ebi.ac.uk/europepmc/webservices/rest
get "$EPMC/PMC12798275/fullTextXML" "$DL/acs/cancer_statistics_2026_PMC12798275.xml"
get "$EPMC/PMC11745215/fullTextXML" "$DL/acs/cancer_statistics_2025_PMC11745215.xml"

# ------------------------------------------------ Human Protein Atlas v26 (the files used carry the MD5 sums of release
# 26.0, server date 2026-11-10; the download URL serves the current release)
get https://www.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip "$PUB/data/hpa/rna_single_cell_type.tsv.zip"
get https://www.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip "$PUB/data/hpa/rna_tissue_consensus.tsv.zip"

# ------------------------------------------------ HGNC complete set (the copy used was last modified 2026-12-18)
get https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt "$PUB/data/hgnc/hgnc_complete_set.tsv"

# ------------------------------------------------ SURFY in silico human surfaceome (Bausch-Fluck et al. 2018, table S3)
get https://wollscheidlab.org/SURFY/table_S3_surfaceome.xlsx "$DL/surfy/table_S3_surfaceome.xlsx"

# ------------------------------------------------ TCGA PanCanAtlas open files (https://gdc.cancer.gov/about-data/publications/pancanatlas)
GDC=https://api.gdc.cancer.gov/data
get "$GDC/3586c0da-64d0-4b74-a449-5ff4d9136611" "$DL/tcga/EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv"  # EB++ RNA-seq, 1.9 GB
get "$GDC/1b5f413e-a8d1-4d10-92eb-7c4ae739ed81" "$DL/tcga/TCGA-CDR-SupplementalTableS1.xlsx"              # clinical data resource (cancer type)
get "$GDC/4f277128-f793-4354-a13d-30cc7fe9f6b5" "$DL/tcga/TCGA_mastercalls.abs_tables_JSedit.fixed.txt"   # ABSOLUTE purity

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "done"
