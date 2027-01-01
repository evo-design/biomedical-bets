#!/usr/bin/env bash
# Download every public input used by analysis/tmem199-ccdc115.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/tmem199-ccdc115/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing (the analysis used copies downloaded on 2026-12-25 and 2026-12-26). All inputs are open access; none needs a
# login or a data access agreement.
#
#   bash analysis/tmem199-ccdc115/fetch_data.sh               # download what is missing (about 22 MB)
#   CHECK_ONLY=1 bash analysis/tmem199-ccdc115/fetch_data.sh  # only check that every URL answers
#
# LOCAL_COPY (optional): a directory holding an earlier download of the supplementary workbook under its published
# name; a file of the expected size is linked instead of downloaded.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/tmem199-ccdc115/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
LOCAL_COPY="${LOCAL_COPY:-}"
FAILED=0

check() {  # check URL: ask for the first byte
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST [EXPECTED_BYTES]
  local url="$1" dest="$2" bytes="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  local base; base=$(basename "$dest")
  if [ -n "$LOCAL_COPY" ] && [ -s "$LOCAL_COPY/$base" ] && { [ -z "$bytes" ] || [ "$(stat -L -c %s "$LOCAL_COPY/$base")" = "$bytes" ]; }; then
    ln -s "$(readlink -f "$LOCAL_COPY/$base")" "$dest"; echo "link $LOCAL_COPY/$base -> $dest"; return 0
  fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -o "$dest.part" "$url"
  if [ -n "$bytes" ] && [ "$(stat -c %s "$dest.part")" != "$bytes" ]; then echo "size mismatch for $url" >&2; exit 1; fi
  mv "$dest.part" "$dest"
  sleep 0.5   # be polite to the REST servers
}

# ---------------------------------------------- Pietzner et al. 2026, Nature Genetics: Supplementary Tables 1-19
# Plasma mass spectrometry (Seer Proteograph XT) pQTLs in 1,418 British South Asians of Genes & Health, with Olink
# and SomaLogic look-ups in the same donors (PMC13447103). sha256 8bd52a3c4bedc317f154247c3d19931ad8c1e1f2bbae8f3f13ff023860e299d2
get "https://pmc-oa-opendata.s3.amazonaws.com/PMC13447103.1/41588_2026_2697_MOESM4_ESM.xlsx" \
    "$DL/41588_2026_2697_MOESM4_ESM.xlsx" 19424730

# ---------------------------------------------- GTEx v8 single-tissue eQTLs of rs312462 (GTEx Portal API v2)
get "https://gtexportal.org/api/v2/association/singleTissueEqtl?variantId=chr17_7010333_G_A_b38&datasetId=gtex_v8&itemsPerPage=250" \
    "$DL/gtex/eqtl_chr17_7010333_G_A_b38.json"

# ---------------------------------------------- GWAS Catalog (REST API v2): published associations of the lead and
# of the ALOX12 cis-pQTL, 12-HETE and platelet-volume variants of the region
for rs in rs312462 rs2271316 rs434844 rs11571337; do
  get "https://www.ebi.ac.uk/gwas/rest/api/v2/associations?rs_id=${rs}&size=500" "$DL/gwascat/${rs}.json"
done

# ---------------------------------------------- Ensembl gene coordinates (GRCh38) for the figure
for g in ALOX12 RNASEK; do
  get "https://rest.ensembl.org/lookup/symbol/homo_sapiens/${g}?content-type=application/json" "$DL/ensembl/${g}.json"
done

# ---------------------------------------------- 1000 Genomes phase 3 phased genotypes (Ensembl REST, GRCh38)
# and the sample panel, for LD with rs312462
get "https://1000genomes.s3.amazonaws.com/release/20130502/integrated_call_samples_v3.20130502.ALL.panel" \
    "$DL/1kg/integrated_call_samples_v3.20130502.ALL.panel"
for rs in rs312462 rs11571337 rs2271316 rs434844; do
  get "https://rest.ensembl.org/variation/human/${rs}?genotypes=1;content-type=application/json" "$DL/1kg/gt_${rs}.json"
done

if [ "$CHECK_ONLY" = "1" ]; then
  [ "$FAILED" = 0 ] || { echo "$FAILED URL(s) failed" >&2; exit 1; }
  echo "all URLs answered"
fi
