#!/usr/bin/env bash
# Download every public input used by analysis/herc1-papss.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/herc1-papss/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing (the analysis used copies downloaded on 2026-12-25 and 2026-12-26). All inputs are open access; none needs a
# login or a data access agreement.
#
#   bash analysis/herc1-papss/fetch_data.sh               # download what is missing (about 22 MB)
#   CHECK_ONLY=1 bash analysis/herc1-papss/fetch_data.sh  # only check that every URL answers
#
# LOCAL_COPY (optional): a directory holding an earlier download of the supplementary workbook under its published
# name; a file of the expected size is linked instead of downloaded.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/herc1-papss/dl"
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

sha() {  # sha FILE SHA256 [warn]: stop on a checksum mismatch, or only warn for live API responses ("warn")
  [ "$CHECK_ONLY" = "1" ] && return 0
  local got; got=$(sha256sum "$1" | cut -d' ' -f1)
  if [ "$got" != "$2" ]; then
    if [ "${3:-}" = "warn" ]; then echo "WARNING: $1 differs from the copy used for the page (sha256 $got, expected $2)" >&2
    else echo "checksum mismatch for $1 (sha256 $got, expected $2)" >&2; exit 1; fi
  fi
}

post() {  # post URL JSON_BODY DEST: a GraphQL query (Open Targets Platform)
  local url="$1" body="$2" dest="$3"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code; code=$(curl -s -o /dev/null -w '%{http_code}' --max-time 120 -X POST -H 'Content-Type: application/json' -d "$body" "$url" || true)
    case "$code" in 200) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "post $url -> $dest"
  curl -fsSL --retry 10 --retry-delay 20 --retry-all-errors -X POST -H 'Content-Type: application/json' -d "$body" -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ---------------------------------------------- Pietzner et al. 2026, Nature Genetics: Supplementary Tables 1-19
# Plasma mass spectrometry (Seer Proteograph XT) pQTLs in 1,418 British South Asians of Genes & Health, with Olink
# and SomaLogic look-ups in overlapping donors of the same cohort (PMC13447103)
get "https://pmc-oa-opendata.s3.amazonaws.com/PMC13447103.1/41588_2026_2697_MOESM4_ESM.xlsx" \
    "$DL/41588_2026_2697_MOESM4_ESM.xlsx" 19424730
sha "$DL/41588_2026_2697_MOESM4_ESM.xlsx" 8bd52a3c4bedc317f154247c3d19931ad8c1e1f2bbae8f3f13ff023860e299d2

# Live REST and GraphQL responses below are not versioned by their servers. The sha256 of each copy used for the page
# is recorded (UniProt release 2026_04, Open Targets Platform data 26.09, Ensembl release 116; downloaded 2026-12-26
# and checked unchanged on 2026-12-28, apart from the order of ClinVar synonyms in the Ensembl record); a later
# download that differs gives a warning, not an error.

# ---------------------------------------------- UniProt canonical sequences: PAPSS1, PAPSS2 (tryptic peptide overlap)
# and HERC1 (residue 76)
for acc in O43252 O95340 Q15751; do
  get "https://rest.uniprot.org/uniprotkb/${acc}.fasta" "$DL/uniprot/${acc}.fasta"
done
sha "$DL/uniprot/O43252.fasta" f0a6b3238400bc1b6f23f41860e130bc54445197385f7266ddc95bb258fccad8 warn
sha "$DL/uniprot/O95340.fasta" d65b91521c613329ec1671a33b241357c79a8e566783049068304a24e6cb329d warn
sha "$DL/uniprot/Q15751.fasta" 377ffed2266dfa8ef8f0b71be49a1f2e9b02468064f47dc201473dad86324097 warn

# ---------------------------------------------- Open Targets Platform (GraphQL API v4): consequences, gnomAD allele
# frequencies and fine-mapped GWAS credible sets of 15_63775396_G_C (the height row of Kim et al. 2026)
post "https://api.platform.opentargets.org/api/v4/graphql" \
  '{"query":"{ variant(variantId: \"15_63775396_G_C\") { id rsIds mostSevereConsequence { label } transcriptConsequences { aminoAcidChange transcriptId isEnsemblCanonical target { approvedSymbol } } alleleFrequencies { populationName alleleFrequency } credibleSets(page:{index:0,size:50}) { count rows { studyLocusId study { id traitFromSource nSamples publicationFirstAuthor pubmedId } beta standardError pValueMantissa pValueExponent effectAlleleFrequencyFromSource locus(variantIds:[\"15_63775396_G_C\"]) { rows { posteriorProbability } } } } } }"}' \
  "$DL/opentargets/variant_15_63775396_G_C.json"
sha "$DL/opentargets/variant_15_63775396_G_C.json" 8e7a9891f50b08cd53e6c1c1612b45c28125a8ba996a22187fb2ab4a28291bc0 warn

# ---------------------------------------------- GWAS Catalog (REST API v2): associations of the lead (none on 2026-12-26)
get "https://www.ebi.ac.uk/gwas/rest/api/v2/associations?rs_id=rs376195217&size=500" "$DL/gwascat/rs376195217.json"
sha "$DL/gwascat/rs376195217.json" 2b7ed8e967b136ce946756a3eb6abd9bd0720c5c1d0d94e581138c51e72afd82 warn

# ---------------------------------------------- 1000 Genomes phase 3 phased genotypes (Ensembl REST, GRCh38)
# and the sample panel, for allele frequencies by population
get "https://1000genomes.s3.amazonaws.com/release/20130502/integrated_call_samples_v3.20130502.ALL.panel" \
    "$DL/1kg/integrated_call_samples_v3.20130502.ALL.panel"
get "https://rest.ensembl.org/variation/human/rs376195217?genotypes=1;content-type=application/json" "$DL/1kg/gt_rs376195217.json"
sha "$DL/1kg/integrated_call_samples_v3.20130502.ALL.panel" b4023dc6ee2d62ee89c8d4d347db4d348e65518d66d346574cdae7a4bbd76858
sha "$DL/1kg/gt_rs376195217.json" ca358d4050de3bab7ab7467ee58c1576b44e4a455bc93dcf7e5f44407e8c06c1 warn

if [ "$CHECK_ONLY" = "1" ]; then
  [ "$FAILED" = 0 ] || { echo "$FAILED URL(s) failed" >&2; exit 1; }
  echo "all URLs answered"
fi
