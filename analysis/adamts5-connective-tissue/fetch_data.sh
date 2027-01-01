#!/usr/bin/env bash
# Download every public input used by analysis/adamts5-connective-tissue.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}           shared public resources (GENCODE)
#   DL     = ${BB_DATA:-data}/adamts5-connective-tissue/dl   inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are skipped.
# All inputs are open-access summary statistics or public web APIs; none needs a login or a data access agreement.
#
#   bash analysis/adamts5-connective-tissue/fetch_data.sh               # download what is missing (about 90 MB)
#   CHECK_ONLY=1 bash analysis/adamts5-connective-tissue/fetch_data.sh  # only check that the sources answer
#
# Requires curl, tabix (htslib with remote-file support) and Python 3 (for the API pulls in 00_fetch_api.py).
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/adamts5-connective-tissue/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
PY="${BB_PYTHON:-python3}"
A=analysis/adamts5-connective-tissue
FAILED=0

check() {  # check URL: 1-byte range request
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

region() {  # region URL REGION DEST: remote tabix query of a bgzipped, indexed summary-statistics file
  local url="$1" reg="$2" dest="$3"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "tabix $url $reg -> $dest"
  local tmp; tmp=$(mktemp -d)
  # tabix caches the remote index in the working directory, so run it in a scratch directory.
  ( cd "$tmp" && tabix "$url" "$reg" ) > "$dest.part"
  rm -rf "$tmp"
  if [ ! -s "$dest.part" ]; then echo "ERROR: empty tabix result for $url $reg" >&2; exit 1; fi
  mv "$dest.part" "$dest"
}

header() {  # header URL DEST: first line of a bgzipped file (Pan-UKB headers do not start with '#')
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  curl -fsL -r 0-65535 "$url" | { gzip -dc 2>/dev/null || true; } | head -1 > "$dest.part"
  if [ ! -s "$dest.part" ]; then echo "ERROR: no header for $url" >&2; exit 1; fi
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- gene annotation
get "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz" \
    "$PUB/raw/gencode_v44_annotation.gtf.gz"

# ---------------------------------------------------------------- NHGRI-EBI GWAS Catalog (UCSC hg38 table)
# UCSC refreshes this table from the GWAS Catalog; the analysis used the file dated 2 December 2026
# (80,378,862 bytes, md5 dd32652a0bb3d631fe64d5454534e017, 1,151,187 rows). A later file may differ slightly.
get "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/gwasCatalog.txt.gz" "$DL/ucsc/gwasCatalog.txt.gz"

# ---------------------------------------------------------------- FinnGen release R12 (public summary statistics)
# Manifest with case and control counts, and region queries of the per-endpoint files (GRCh38).
FG=https://storage.googleapis.com/finngen-public-data-r12/summary_stats
get "$FG/finngen_R12_manifest.tsv" "$DL/finngen_r12/finngen_R12_manifest.tsv"
WIN21="21:25917922-27967641"          # ADAMTS5 +/- 1 Mb (GENCODE v44 26,917,922-26,967,088; Ensembl end 26,967,641)
for E in N14_FEMGENPROL ABDOM_HERNIA K11_UMBHER K11_VENTHER K11_HERING K11_HERNIA K11_DIAHER M13_DUPUTRYEN \
         M13_ARTHROSIS M13_ARTHROSIS_KNEE M13_ARTHTROSIS_COX M13_ARTHTROSIS_COX_PRIM_HIPSURG \
         M13_ARTHROSIS_KNEE_PRIM_KNEESURG; do
  region "$FG/release/finngen_R12_${E}.gz" "$WIN21" "$DL/finngen_r12/region_chr21_${E}.tsv"
done
# Positive control: HMGCR (GENCODE v44 chr5:75,336,329-75,364,001) and type 2 diabetes.
region "$FG/release/finngen_R12_T2D.gz" "5:75320000-75380000" "$DL/finngen_r12/region_chr5_T2D.tsv"
if [ "$CHECK_ONLY" != "1" ]; then
  [ -s "$DL/finngen_r12/header.tsv" ] || \
    ( cd "$(mktemp -d)" && tabix -H "$FG/release/finngen_R12_ABDOM_HERNIA.gz" ) > "$DL/finngen_r12/header.tsv"
fi
# Phenome-wide results for rs235929 (21-27264365-G-C) from the FinnGen R12 browser API. The API returns beta and P
# for endpoints with P < 0.05 and leaves the others empty.
get "https://r12.finngen.fi/api/variant/21-27264365-G-C" "$DL/finngen_r12/phewas_21-27264365-G-C.json"

# ---------------------------------------------------------------- Pan-UK Biobank (release 2020, GRCh37)
# European-ancestry analysis of UK Biobank. Region queries around the ADAMTS5 haplotype (rs235929 is
# 21:28,636,684 on GRCh37) and around HMGCR (5:74,632,154-74,657,929 on GRCh37).
PU=https://pan-ukb-us-east-1.s3.amazonaws.com
get "$PU/sumstats_release/phenotype_manifest.tsv.bgz" "$DL/panukb/phenotype_manifest.tsv.bgz"
for P in icd10-K42-both_sexes icd10-K43-both_sexes icd10-K40-both_sexes phecode-550-both_sexes \
         icd10-N81-both_sexes phecode-728.71-both_sexes phecode-740-both_sexes; do
  region "$PU/sumstats_flat_files/${P}.tsv.bgz" "21:28630000-28650000" "$DL/panukb/region_chr21_${P}.tsv"
  header "$PU/sumstats_flat_files/${P}.tsv.bgz" "$DL/panukb/header_${P}.tsv"
done
region "$PU/sumstats_flat_files/phecode-250.2-both_sexes.tsv.bgz" "5:74630000-74670000" \
       "$DL/panukb/region_chr5_phecode-250.2-both_sexes.tsv"
header "$PU/sumstats_flat_files/phecode-250.2-both_sexes.tsv.bgz" "$DL/panukb/header_phecode-250.2-both_sexes.tsv"

# ---------------------------------------------------------------- 1000 Genomes phase 3 (GRCh37), for haplotype phase
# Phased genotypes around the haplotype (21:28,630,000-28,650,000 on GRCh37) and the sample panel (super-populations).
KG=https://1000genomes.s3.amazonaws.com/release/20130502
get "$KG/integrated_call_samples_v3.20130502.ALL.panel" "$DL/1kg/integrated_call_samples_v3.20130502.ALL.panel"
region "$KG/ALL.chr21.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz" "21:28630000-28650000" \
       "$DL/1kg/region_chr21.vcf"
if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$DL/1kg/header.vcf" ]; then
  ( cd "$(mktemp -d)" && tabix -H "$KG/ALL.chr21.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz" ) \
    | tail -1 > "$DL/1kg/header.vcf"
fi

# ---------------------------------------------------------------- web APIs: GTEx v8 and ClinicalTrials.gov
# GTEx Portal API v2 (gtex_v8 eQTLs) and ClinicalTrials.gov API v2.
if [ "$CHECK_ONLY" = "1" ]; then
  check "https://gtexportal.org/api/v2/dataset/tissueSiteDetail?datasetId=gtex_v8"
  check "https://clinicaltrials.gov/api/v2/studies/NCT03595618"
else
  $PY -I $A/00_fetch_api.py
fi

if [ "$CHECK_ONLY" = "1" ] && [ "$FAILED" -gt 0 ]; then echo "$FAILED source(s) failed" >&2; exit 1; fi
echo "fetch_data.sh done"
