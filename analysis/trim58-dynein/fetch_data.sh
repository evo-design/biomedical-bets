#!/usr/bin/env bash
# Download every public input used by analysis/trim58-dynein.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/trim58-dynein/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing (the analysis used copies downloaded on 2026-12-25 and 2026-12-26). All inputs are open access; none needs a
# login or a data access agreement.
#
#   bash analysis/trim58-dynein/fetch_data.sh               # download what is missing (about 25 MB)
#   CHECK_ONLY=1 bash analysis/trim58-dynein/fetch_data.sh  # only check that every URL answers
#
# LOCAL_COPY (optional): a directory holding earlier downloads of the three files below under their published names;
# files of the expected size are linked instead of downloaded.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/trim58-dynein/dl"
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

# ---------------------------------------------- hu.MAP 3.0 protein complexes (Fischer et al. 2025, Mol Syst Biol)
# md5 6f7902d9478c18bea8dd282f766f0187
get "https://humap3.proteincomplexes.org/static/downloads/humap3/hu.MAP3.0_complexes_wConfidenceScores_total15326_wGenenames_20240922.csv" \
    "$DL/hu.MAP3.0_complexes_wConfidenceScores_total15326_wGenenames_20240922.csv" 1271417

# ---------------------------------------------- Huang et al. 2021, Sci Rep: classified human platelet proteome
# Supplementary Datafile 1 (PMC8196183). sha256 f0333ca3cf5c4f474be2529b826bd7b6d6feec3db09dad4fe6043d461c09c5f5
get "https://pmc-oa-opendata.s3.amazonaws.com/PMC8196183.1/41598_2021_91661_MOESM1_ESM.xlsx" \
    "$DL/41598_2021_91661_MOESM1_ESM.xlsx" 5018587

# ---------------------------------------------- UniProt Q8NG06 (TRIM58): domain boundaries
get "https://rest.uniprot.org/uniprotkb/Q8NG06.json" "$DL/uniprot_Q8NG06.json"

# ---------------------------------------------- GWAS Catalog (REST API v2): published associations of the
# TRIM58 missense allele, two of its proxies and a TRIM58-raising variant in other cohorts
for rs in rs1339847 rs4925753 rs4925749 rs10749636; do
  get "https://www.ebi.ac.uk/gwas/rest/api/v2/associations?rs_id=${rs}&size=500" "$DL/gwascat/${rs}.json"
done
# the ARHGEF3 platelet-locus lead has 1,753 rows (four pages of 500)
for p in 0 1 2 3; do
  get "https://www.ebi.ac.uk/gwas/rest/api/v2/associations?rs_id=rs1354034&size=500&page=${p}" "$DL/gwascat/rs1354034_p${p}.json"
done

# ---------------------------------------------- 1000 Genomes phase 3 phased genotypes (Ensembl REST, GRCh38)
# and the sample panel, for LD and allele phase between the TRIM58 variants
get "https://1000genomes.s3.amazonaws.com/release/20130502/integrated_call_samples_v3.20130502.ALL.panel" \
    "$DL/1kg/integrated_call_samples_v3.20130502.ALL.panel"
for rs in rs1339847 rs4925753 rs4925749 rs10749636 rs11204523 rs9787332 rs12045264 rs9787213 rs35340377; do
  get "https://rest.ensembl.org/variation/human/${rs}?genotypes=1;content-type=application/json" "$DL/1kg/gt_${rs}.json"
done

if [ "$CHECK_ONLY" = "1" ]; then
  [ "$FAILED" = 0 ] || { echo "$FAILED URL(s) failed" >&2; exit 1; }
  echo "all URLs answered"
fi
