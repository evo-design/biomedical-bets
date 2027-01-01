#!/usr/bin/env bash
# Download every public input used by analysis/plod2-osteoarthritis.
#
# Destinations follow shared/paths.py: DL = ${BB_DATA:-data}/plod2-osteoarthritis/dl
# Run from the repository root. Files that already exist and are non-empty are kept (a symbolic link to an existing
# copy of the same public file counts). All inputs are open-access summary statistics or public web APIs.
#
#   bash analysis/plod2-osteoarthritis/fetch_data.sh               # download what is missing (about 370 MB)
#   CHECK_ONLY=1 bash analysis/plod2-osteoarthritis/fetch_data.sh  # only check that the sources answer
#
# Requires curl, tabix (htslib with remote-file support) and Python 3 (for the API pulls in 00_fetch_api.py).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/plod2-osteoarthritis/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
PY="${BB_PYTHON:-python3}"
A=analysis/plod2-osteoarthritis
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

region() {  # region URL REGION DEST: the file's first (header) line, then a remote tabix query of a bgzipped, indexed file
  local url="$1" reg="$2" dest="$3"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "tabix $url $reg -> $dest"
  curl -fsL -r 0-65535 "$url" | { gzip -dc 2>/dev/null || true; } | head -1 > "$dest.part"
  local tmp; tmp=$(mktemp -d)
  # tabix caches the remote index in the working directory, so run it in a scratch directory.
  ( cd "$tmp" && tabix "$url" "$reg" ) >> "$dest.part"
  rm -rf "$tmp"
  if [ "$(wc -l < "$dest.part")" -lt 3 ]; then echo "ERROR: empty tabix result for $url $reg" >&2; exit 1; fi
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- FinnGen release R12 (public, GRCh38)
FG=https://storage.googleapis.com/finngen-public-data-r12
# Gene-level loss-of-function burden results (regenie burden test of stop-gained, frameshift and essential splice variants with MAF < 1%) for all
# 2,466 endpoints, and the list of variants in each gene's mask.
get "$FG/lof/data/finngen_R12_lof.txt.gz" "$DL/finngen_r12/finngen_R12_lof.txt.gz"
get "$FG/lof/data/finngen_R12_lof_variants.txt" "$DL/finngen_r12/finngen_R12_lof_variants.txt"
get "$FG/lof/finngen_R12_lof_readme" "$DL/finngen_r12/finngen_R12_lof_readme"
# Endpoint manifest (case and control counts).
get "$FG/summary_stats/finngen_R12_manifest.tsv" "$DL/finngen_r12/finngen_R12_manifest.tsv"
# Single-variant summary statistics in the PLOD2 region (chr3:145.80-146.35 Mb) for five osteoarthritis endpoints.
REG="3:145800000-146350000"
for E in M13_ARTHROSIS_INCLAVO M13_ARTHROSIS M13_ARTHTROSIS_COX M13_ARTHROSIS_KNEE M13_ARTHTROSIS_COX_PRIM_HIPSURG; do
  region "$FG/summary_stats/release/finngen_R12_${E}.gz" "$REG" "$DL/finngen_r12/region_${E}.tsv"
done
# SuSiE fine-mapping (per-variant posterior inclusion probabilities) in the same region.
for E in M13_ARTHROSIS M13_ARTHTROSIS_COX M13_ARTHROSIS_KNEE; do
  region "$FG/finemap/full/susie/finngen_R12_${E}.SUSIE.snp.bgz" "chr$REG" "$DL/finngen_r12/susie_${E}.tsv"
done

# ---------------------------------------------------------------- FinnGen R10 SomaScan plasma protein QTLs (public)
# Aptamer seq.6923.1 targets PLOD2 (lysyl hydroxylase 2); 828 participants of batch 2.
SO=https://storage.googleapis.com/finngen-public-data-r10/omics/proteomics/release_2023_03_02/data/Somascan
get "$SO/probe_map.tsv" "$DL/somascan_r10/probe_map.tsv"
region "$SO/pQTL/SomaScan_Batch2_seq.6923.1.txt.gz" "$REG" "$DL/somascan_r10/region_seq.6923.1.tsv"

# ---------------------------------------------------------------- web APIs: Genebass (UK Biobank exomes), GWAS Catalog
if [ "$CHECK_ONLY" = "1" ]; then
  check "https://main.genebass.org/api/phenotypes"
  check "https://www.ebi.ac.uk/gwas/rest/api/v2/associations?rs_id=rs6801418"
else
  $PY -I $A/00_fetch_api.py "$DL"
fi

if [ "$CHECK_ONLY" = "1" ] && [ "$FAILED" -gt 0 ]; then echo "$FAILED source(s) failed" >&2; exit 1; fi
echo "fetch_data.sh done"
