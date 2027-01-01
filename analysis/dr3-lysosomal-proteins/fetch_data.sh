#!/usr/bin/env bash
# Download the public inputs of the dr3-lysosomal-proteins analysis. Run from the repository root:
#   bash analysis/dr3-lysosomal-proteins/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/dr3-lysosomal-proteins/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/dr3-lysosomal-proteins/. Existing files are kept, so a second run downloads nothing.
# All inputs are open access.
set -euo pipefail
DATA="${BB_DATA:-data}"
OWN="$DATA/dr3-lysosomal-proteins"
A="$(dirname "$0")"
CHECK_ONLY="${CHECK_ONLY:-0}"
PY="${BB_PYTHON:-python3}"
TABIX="${TABIX:-tabix}"
BGZIP="${BGZIP:-bgzip}"
mkdir -p "$OWN"/{krishna,pylib,imgt,kg,sumstats,fenland}

get() {  # get <url> <destination> [sha256]
  if [ "$CHECK_ONLY" = "1" ]; then
    code=$(curl -sL --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
    case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; exit 1 ;; esac
    return
  fi
  if [ -s "$2" ]; then echo "have $2"; else
    echo "fetch $1"
    curl -fL --retry 5 --retry-delay 10 -o "$2.part" "$1"
    mv "$2.part" "$2"
  fi
  if [ -n "${3:-}" ]; then echo "$3  $2" | sha256sum -c --quiet; fi
}

# Krishna et al. 2024 (Nature Communications 15:6469), Supplementary Data 1-21 (Excel 97 files in one zip), from the
# PubMed Central open-access copy of PMC11291675 (the same file is MOESM4 on the journal site)
get https://pmc-oa-opendata.s3.amazonaws.com/PMC11291675.1/41467_2024_50583_MOESM4_ESM.zip \
    "$OWN/krishna/41467_2024_50583_MOESM4_ESM.zip" 1b00fe5ff865e600d72e8fadb41021dce55a4f3e756137920907b4b3edf5874c
# xlrd 2.0.1 (pure Python) reads the Excel 97 tables; the pinned wheel is imported directly by 01_krishna.py
get "https://files.pythonhosted.org/packages/a6/0c/c2a72d51fe56e08a08acc85d13013558a2d793028ae7385448a6ccdfae64/xlrd-2.0.1-py2.py3-none-any.whl" \
    "$OWN/pylib/xlrd-2.0.1-py2.py3-none-any.whl" 6a33ee89877bd9abc1158129f6e94be74e2679636b8a205b43b85206c3f0bbdd

# IPD-IMGT/HLA release 3.66.0 protein alignment of HLA-DRB1
get https://raw.githubusercontent.com/ANHIG/IMGTHLA/3660/alignments/DRB1_prot.txt "$OWN/imgt/DRB1_prot_3660.txt" \
    a5497b27f5fa3344bf4ada30b8cdb53f99996316ecc3291adcf592817af1cbd0

# 1000 Genomes phase 3: HLA types of the 2,504 panel samples (Abi-Rached et al. 2018), the sample panel, and the
# GRCh37 genotypes of the extended MHC (chr6:28,477,797-33,448,354)
get http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HLA_types/20181129_HLA_types_full_1000_Genomes_Project_panel.txt \
    "$OWN/kg/20181129_HLA_types_full_1000_Genomes_Project_panel.txt" \
    570b5cc5523273826a5695452f18b77f8742e568e1e35a34aed5d2a313472e8e
get http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel \
    "$OWN/kg/integrated_call_samples_v3.20130502.ALL.panel" \
    b4023dc6ee2d62ee89c8d4d347db4d348e65518d66d346574cdae7a4bbd76858
# The v5a release (with rsIDs) is kept on the NCBI mirror; the EBI copy is now v5b, without rsIDs
KGVCF=https://ftp-trace.ncbi.nih.gov/1000genomes/ftp/release/20130502/ALL.chr6.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz
if [ "$CHECK_ONLY" = "1" ]; then get "$KGVCF" /dev/null
elif [ -s "$OWN/kg/chr6_mhc_grch37.vcf.gz" ]; then echo "have $OWN/kg/chr6_mhc_grch37.vcf.gz"
else
  echo "tabix $KGVCF 6:28477797-33448354"
  tmp=$(mktemp -d)
  ( cd "$tmp" && "$TABIX" -h "$KGVCF" 6:28477797-33448354 | "$BGZIP" -c > mhc.vcf.gz )
  mv "$tmp/mhc.vcf.gz" "$OWN/kg/chr6_mhc_grch37.vcf.gz"; rm -rf "$tmp"
fi

# GWAS Catalog submitted summary statistics (GRCh37) of 11 SomaScan aptamer files for ADA2, IGF2R, RNASE6, CPVL and
# CTSC: AGES (Gudjonsson et al. 2022; plain .tsv, read by HTTP range requests) and INTERVAL (Sun et al. 2018; .tsv.gz,
# downloaded whole, about 126 MB each, then deleted). Only the extended MHC and each protein's cis window are kept.
# Accessions: study_map.tsv; files are under http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/.
if [ "$CHECK_ONLY" = "1" ]; then
  get http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90088001-GCST90089000/GCST90088485/GCST90088485_buildGRCh37.tsv /dev/null
  get http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90240001-GCST90241000/GCST90240631/GCST90240631_GRCh37.tsv.gz /dev/null
else
  "$PY" "$A/00_extract_regions.py" "$A/study_map.tsv" "$A/gene_coords_grch37.txt" "$OWN/sumstats" "$OWN/tmp_extract" 4
fi

# Fenland SomaScan v4 (Pietzner et al. 2021): the DR3 tag rs2187668 for six aptamers, through the study's public
# look-up service (omicscience.org, GRCh37)
if [ "$CHECK_ONLY" = "1" ]; then
  # the service's certificate chain is incomplete, so this check (like the fetch) does not verify it
  code=$(curl -skL -o /dev/null -w '%{http_code}' --max-time 120 "https://omicscience.org/apps/pgwas/" || true)
  case "$code" in 200) echo "ok   $code  https://omicscience.org/apps/pgwas/" ;; *) echo "FAIL $code  omicscience.org" >&2; exit 1 ;; esac
else
  "$PY" "$A/00_fetch_fenland.py" "$OWN/fenland"
fi
echo "done"
