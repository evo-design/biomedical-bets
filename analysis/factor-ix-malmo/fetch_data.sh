#!/usr/bin/env bash
# Download every public input used by analysis/factor-ix-malmo.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/factor-ix-malmo/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing (the analysis used copies downloaded on 2026-12-25 and 2026-12-26). All inputs are open access; none needs a
# login or a data access agreement.
#
#   bash analysis/factor-ix-malmo/fetch_data.sh               # download what is missing (about 4.6 GB, mostly Open Targets)
#   CHECK_ONLY=1 bash analysis/factor-ix-malmo/fetch_data.sh  # only check that every URL answers
#
# FinnGen summary statistics are bgzipped and tabix-indexed on FinnGen's public bucket, so only the rows of the F9
# region (chrX 139.0-140.1 Mb, GRCh38; FinnGen calls chromosome X "23") are read by remote tabix query.
#
# Needs curl, the tabix command (htslib; BB_TABIX to override) and Python (BB_PYTHON, default python3).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/factor-ix-malmo/dl"
PY="${BB_PYTHON:-python3}"
TABIX="${BB_TABIX:-tabix}"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

check() {  # check URL: ask for the first byte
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
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
  sleep 0.5   # be polite to the REST servers
}

region() {  # region URL DEST REGION   remote tabix query; the file's first line (column names) goes on top
  local url="$1" dest="$2"; shift 2
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "tabix $url $* -> $dest"
  local tmp; tmp=$(mktemp -d)
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -r 0-65535 -o "$tmp/head.gz" "$url"
  "$PY" -I -c "import sys,zlib; d=zlib.decompressobj(31).decompress(open(sys.argv[1],'rb').read()); print(d.split(b'\n')[0].decode())" \
    "$tmp/head.gz" > "$dest.part"
  local ok=0
  for attempt in 1 2 3 4 5 6; do
    if ( cd "$tmp" && "$TABIX" "$url" "$@" > rows.tsv ); then ok=1; break; fi
    echo "  tabix attempt $attempt failed; retrying" >&2; sleep $((attempt * 15))
  done
  [ "$ok" = 1 ] || { echo "remote tabix failed for $url" >&2; exit 1; }
  [ -s "$tmp/rows.tsv" ] || { echo "remote tabix returned no rows for $url $*" >&2; exit 1; }
  cat "$tmp/rows.tsv" >> "$dest.part"
  rm -rf "$tmp"
  mv "$dest.part" "$dest"
}

REG=23:139000000-140100000

# ------------------------------------------------ FinnGen R12 disease endpoints (Kurki et al. 2023), F9 region
FG12=https://storage.googleapis.com/finngen-public-data-r12
get "$FG12/finngen_R12_pheno_n.tsv" "$DL/finngen/finngen_R12_pheno_n.tsv"
for ep in I9_VTE I9_PULMEMB; do
  region "$FG12/summary_stats/release/finngen_R12_${ep}.gz" "$DL/finngen/finngen_R12_${ep}_F9region.tsv" "$REG"
done

# ------------------------------------------------ FinnGen R10 protein QTLs (Olink Explore 3072, 619 people; SomaScan
# v4.1, 828 people), F9 region; the README of the release describes the columns.
PQ=https://storage.googleapis.com/finngen-public-data-r10/omics/proteomics/release_2023_03_02
get "$PQ/README.md" "$DL/finngen_pqtl/README.md"
for f in Olink/pQTL/Olink_Batch1_F9 Somascan/pQTL/SomaScan_Batch2_seq.4876.32 Somascan/pQTL/SomaScan_Batch2_seq.5307.12; do
  region "$PQ/data/$f.txt.gz" "$DL/finngen_pqtl/$(basename $f)_F9region.tsv" "$REG"
done

# ------------------------------------------------ Open Targets Platform release 26.12 (UK Biobank Pharma Proteomics
# Project Olink pQTL credible sets; GWAS credible sets), parquet. Part names as listed on the FTP server.
OT=https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output
get "$OT/credible_set/00000000.parquet" "$DL/opentargets_26.12/credible_set/00000000.parquet"
for p in 00000000 00000001; do
  get "$OT/study/$p.parquet" "$DL/opentargets_26.12/study/$p.parquet"
done
for i in $(seq 0 19); do
  p=$(printf '%08x' "$i")
  get "$OT/credible_set_variant/$p.parquet" "$DL/opentargets_26.12/credible_set_variant/$p.parquet"
done

# ------------------------------------------------ Supplementary tables (PMC Open Access subset on AWS)
S3="https://pmc-oa-opendata.s3.amazonaws.com"
# Eldjarn et al. 2023, Nature (PMC10567571): Olink and SomaScan pQTLs in Iceland and UK Biobank (ST6, ST19, ST25,
# ST30, ST31). Publisher copy:
# https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-023-06563-x/MediaObjects/41586_2023_6563_MOESM3_ESM.xlsx
get "$S3/PMC10567571.1/41586_2023_6563_MOESM3_ESM.xlsx" "$DL/eldjarn2023/41586_2023_6563_MOESM3_ESM.xlsx"
# Cai et al. 2025, Genome Biology (PMC12243311): Olink pQTLs in African American and non-Hispanic White participants
# (Table S2)
get "$S3/PMC12243311.1/13059_2025_3671_MOESM1_ESM.xlsx" "$DL/cai2025/13059_2025_3671_MOESM1_ESM.xlsx"
# Netherlands Epidemiology of Obesity study, EJHaem 2024 (PMC10887265): VTE variants and coagulation factor levels
# (Tables S1-S3)
get "$S3/PMC10887265.1/JHA2-5-47-s001.xlsx" "$DL/neo2024/JHA2-5-47-s001.xlsx"

# ------------------------------------------------ Ensembl REST (GRCh38): 1000 Genomes phase 3 genotypes of the two F9
# variants and the sample lists of four European populations, for signed LD
ENS=https://rest.ensembl.org
for rs in rs6048 rs12008759; do
  get "$ENS/variation/human/${rs}?genotypes=1;content-type=application/json" "$DL/ensembl/genotypes_${rs}.json"
done
for pop in EUR FIN GBR CEU; do
  get "$ENS/info/variation/populations/human/1000GENOMES:phase_3:${pop}?content-type=application/json" \
      "$DL/ensembl/population_${pop}.json"
done
get "$ENS/vep/human/id/rs6048?content-type=application/json;canonical=1" "$DL/ensembl/vep_rs6048.json"

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
