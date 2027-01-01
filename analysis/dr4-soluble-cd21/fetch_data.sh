#!/usr/bin/env bash
# Download the public inputs of the dr4-soluble-cd21 analysis. Run from the repository root:
#   bash analysis/dr4-soluble-cd21/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/dr4-soluble-cd21/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/dr4-soluble-cd21/. Existing files are kept, so a second run downloads nothing.
# All inputs are open access. Region extracts (tabix) are written to a .part file and moved into place only when
# complete; an empty extract is an error.
set -euo pipefail
DATA="${BB_DATA:-data}"
OWN="$DATA/dr4-soluble-cd21"
A="$(dirname "$0")"
CHECK_ONLY="${CHECK_ONLY:-0}"
PY="${BB_PYTHON:-python3}"
TABIX="${TABIX:-tabix}"
BGZIP="${BGZIP:-bgzip}"
mkdir -p "$OWN"/{krishna,pylib,imgt,kg,gwascat,fenland}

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

region() {  # region <bgzipped, tabix-indexed url> <region> <destination .tsv.gz> ; keeps the file's header line
  if [ "$CHECK_ONLY" = "1" ]; then get "$1" /dev/null; return; fi
  if [ -s "$3" ]; then echo "have $3"; return; fi
  echo "tabix $1 $2"
  local tmp; tmp=$(mktemp -d)
  # GWAS Catalog harmonised files carry an uncommented header line, which tabix -H does not return: read it by range
  ( cd "$tmp" && curl -fsS -r 0-65535 "$1" | gzip -dc 2>/dev/null | head -1 > header.txt ) || true
  [ -s "$tmp/header.txt" ] || { echo "could not read the header of $1" >&2; exit 1; }
  ( cd "$tmp" && "$TABIX" "$1" "$2" > body.txt )
  [ -s "$tmp/body.txt" ] || { echo "no rows for $2 in $1" >&2; exit 1; }
  cat "$tmp/header.txt" "$tmp/body.txt" | gzip -n > "$3.part"
  mv "$3.part" "$3"
  rm -rf "$tmp"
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

# GWAS Catalog harmonised summary statistics (GRCh38) for CR2, extended MHC and the CR2 cis window (CR2 +/- 1 Mb):
#   GCST90618558  plasma SomaScan 7k (Yang et al. 2025), n 2,338
#   GCST90422736  cerebrospinal fluid SomaScan 7k (Western et al. 2024), n 2,721
#   GCST90453198  plasma mass spectrometry, children and adolescents (Niu et al. 2025), n 1,909
GC=http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics
for spec in GCST90618001-GCST90619000/GCST90618558 GCST90422001-GCST90423000/GCST90422736 \
            GCST90453001-GCST90454000/GCST90453198; do
  acc=${spec#*/}
  url="$GC/$spec/harmonised/$acc.h.tsv.gz"
  region "$url" 6:28510120-33480577 "$OWN/gwascat/${acc}_mhc.tsv.gz"
  region "$url" 1:206454230-208489895 "$OWN/gwascat/${acc}_cis.tsv.gz"
done

# GWAS Catalog curated associations of the Fenland SomaScan CR2 study (Pietzner et al. 2021, GCST90247168)
get "https://www.ebi.ac.uk/gwas/rest/api/v2/associations?accession_id=GCST90247168&size=200" \
    "$OWN/gwascat/GCST90247168_associations.json"

# Fenland SomaScan v4 summary statistics for the CR2 aptamer (SeqId 15570-99), through the study's public look-up
# service (omicscience.org, GRCh37), for the extended MHC and the CR2 cis window
if [ "$CHECK_ONLY" = "1" ]; then
  # the service's certificate chain is incomplete, so this check (like the fetch) does not verify it
  code=$(curl -skL -o /dev/null -w '%{http_code}' --max-time 120 "https://omicscience.org/apps/pgwas/" || true)
  case "$code" in 200) echo "ok   $code  https://omicscience.org/apps/pgwas/" ;; *) echo "FAIL $code  omicscience.org" >&2; exit 1 ;; esac
else
  "$PY" "$A/00_fetch_fenland.py" "$OWN/fenland"
fi
echo "done"
